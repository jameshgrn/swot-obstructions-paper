"""Read the compact prepared inputs and restore original map row order.

These helpers only unpack existing inputs. They do not fit or generate splits.
"""
from __future__ import annotations
import csv
import json
from pathlib import Path
import shutil
import numpy as np
import pandas as pd
from .height_basis import design
from .height_model import fitting_weights
from .height_uncertainty import VARIANTS

def read_csv(path):
    return pd.read_csv(path, float_precision='round_trip', keep_default_na=False, na_values=[''])

def decoded_cost_maps(input_folder):
    """Yield every map's filename, original columns and original ordered rows."""
    folder = Path(input_folder)
    fit = read_csv(folder / 'cost_fit.csv')
    with np.load(folder / 'cost_splits.npz', allow_pickle=False) as saved:
        ids = saved['record_id']
        if ids.tolist() != fit.record_id.tolist():
            raise ValueError('Cost split record order differs from the fitting input')
        project = fit.set_index('record_id').project_group.to_dict()
        def decode(indices, repeats=None, folds=None):
            result = []
            for i, record in enumerate(indices):
                rid = str(ids[record])
                row = {'record_id': rid, 'project_group': str(project[rid])}
                if repeats is not None:
                    row.update(repeat=str(int(repeats[i])), fold=str(int(folds[i])))
                result.append(row)
            return result
        for task_index, task in enumerate(saved['task']):
            for mode, stem in [('training', 'training'), ('heldout', 'heldout'), ('inner', 'inner_assignments')]:
                first, last = saved[mode + '_offset'][task_index:task_index + 2]
                indices = saved[mode + '_record_index'][first:last]
                if mode == 'inner':
                    rows = decode(indices, saved['inner_repeat'][first:last], saved['inner_fold'][first:last])
                    columns = ['record_id', 'project_group', 'repeat', 'fold']
                else:
                    rows = decode(indices)
                    columns = ['record_id', 'project_group']
                yield str(task) + '/' + stem + '.csv', columns, rows
        yield 'outer_assignments.csv', ['record_id', 'project_group', 'repeat', 'fold'], decode(
            saved['outer_record_index'], saved['outer_repeat'], saved['outer_fold'])

def materialize_cost_inputs(destination, input_folder):
    """Restore prepared tables/maps to a new directory; perform no fitting."""
    destination, folder = Path(destination), Path(input_folder)
    if destination.exists():
        raise FileExistsError('Choose a new directory to preserve existing model work')
    destination.mkdir(parents=True)
    (destination / 'evidence').mkdir()
    (destination / 'split_maps').mkdir()
    for source, target in [('cost_fit.csv', 'evidence/candidate_fit.csv'),
                           ('cost_weights.csv', 'evidence/monetary_observation_weights.csv'),
                           ('cost_tasks.csv', 'split_maps/tasks.csv'),
                           ('cost_protocol.json', 'protocol.json')]:
        shutil.copyfile(folder / source, destination / target)
    for filename, columns, rows in decoded_cost_maps(folder):
        path = destination / 'split_maps' / filename
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open('x', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=columns, lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    return read_csv(destination / 'split_maps/tasks.csv')

def load_height_inputs(input_folder):
    """Return prepared calibration, saved models and cross-fitted residual rows."""
    folder = Path(input_folder)
    calibration = read_csv(folder / 'height_calibration.csv')
    models = json.loads((folder / 'height_models.json').read_text())
    with np.load(folder / 'height_residuals.npz', allow_pickle=False) as saved:
        residuals = calibration.iloc[saved['record_index']].reset_index(drop=True)
        residuals['variant'] = saved['variant'][saved['variant_index']]
        residuals['predicted_m'] = saved['predicted_m']
        residuals['log_residual'] = saved['log_residual']
    return calibration, models, residuals

def prepare_height_packs(calibration, models, residuals):
    """Construct fixed-basis bootstrap packs and sorted all-row residual packs.

    This is the original numerical pack construction with input tables supplied
    directly. The obsolete nearest-100 residual lookup is not constructed.
    """
    packs, exact_packs = {}, {}
    for iv, variant in enumerate(VARIANTS):
        model = models[variant]
        data = (calibration[~calibration.source.str.startswith('Wisconsin')].copy()
                if variant == 'without_wisconsin' else calibration.copy())
        assert len(data) == (2737 if variant == 'without_wisconsin' else 5990)
        data = data.reset_index(drop=True)
        facilities = np.array(sorted(data.facility.unique()))
        facility_map = {facility: i for i, facility in enumerate(facilities)}
        facility_index = data.facility.map(facility_map).to_numpy()
        x = design(np.log(data.head_m.to_numpy()), np.array(model['knots']))
        k, alpha = model['param']
        penalty = np.zeros((k - 1, k + 1))
        delta = np.diff(model['knots'])
        for i in range(k - 1):
            penalty[i, i + 1] = -1 / delta[i]
            penalty[i, i + 2] = 1 / delta[i + 1]
        packs[variant] = {
            'model': model, 'data': data, 'x': x, 'y': np.log(data.height_m.to_numpy()),
            'pen': np.sqrt(alpha) * penalty,
            'weight': fitting_weights(data, variant == 'equal_source'),
            'facidx': facility_index, 'nfac': len(facilities), 'variant_index': iv,
        }
        frame = residuals[residuals.variant.eq(variant)].copy()
        if variant == 'without_wisconsin':
            frame = frame[~frame.source.str.startswith('Wisconsin')].copy()
        frame = frame.reset_index(drop=True)
        assert set(frame.record_id) == set(data.record_id)
        row_facility = frame.facility.map(facility_map).to_numpy(np.int64)
        row_base = (1. / frame.groupby('facility').facility.transform('size')).to_numpy(float)
        order = np.argsort(frame.log_residual.to_numpy(float), kind='stable')
        sources = sorted(frame.source.unique())
        source_map = {source: i for i, source in enumerate(sources)}
        exact_packs[variant] = {
            'variant': variant,
            'log_row_head': np.log(frame.head_m.to_numpy(float)[order]),
            'row_base_weight': row_base[order], 'row_facility': row_facility[order],
            'row_source': frame.source.map(source_map).to_numpy(np.int64)[order],
            'nsource': len(sources), 'residual': frame.log_residual.to_numpy(float)[order],
        }
    return packs, exact_packs
