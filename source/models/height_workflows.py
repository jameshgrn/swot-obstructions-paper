"""Prepared-table adapters around the original fit/CV and validation loops."""
from __future__ import annotations
from collections.abc import Mapping
import numpy as np
import pandas as pd
from .height_model import fit_pooled, predict_pooled, tune_pooled
from .height_uncertainty import VARIANTS
from .height_validation import conditional_quantiles, summarize_coverage

def _require_columns(frame, columns, label):
    missing = sorted(set(columns) - set(frame.columns))
    if missing:
        raise ValueError(f'{label} is missing columns: {", ".join(missing)}')


def _require_model(model, label):
    if not isinstance(model, Mapping):
        raise ValueError(f'{label} must be a saved model dictionary')
    required = {'param', 'knots', 'beta', 'partial'}
    if model.get('partial'):
        required.add('sources')
    missing = sorted(required - set(model))
    if missing:
        raise ValueError(f'{label} is missing fields: {", ".join(missing)}')
    return model


def _pooled_reference(saved):
    if not isinstance(saved, Mapping):
        raise ValueError('Saved full models must be a dictionary containing pooled')
    if 'pooled_head_only_all' in saved:
        model = saved['pooled_head_only_all']
    elif 'pooled' in saved:
        model = saved['pooled']
    else:
        raise ValueError('Saved full models need pooled or pooled_head_only_all')
    return _require_model(model, 'Saved pooled model')


def _split_model_map(saved_models):
    if isinstance(saved_models, Mapping):
        rows = saved_models.items()
    elif isinstance(saved_models, (list, tuple)):
        if any(not isinstance(row, Mapping) or not {'repeat', 'model'} <= set(row)
               for row in saved_models):
            raise ValueError('Saved validation rows need repeat and model fields')
        rows = ((row['repeat'], row['model']) for row in saved_models)
    else:
        raise ValueError('Saved validation models need repeat/model rows or a repeat-to-model dictionary')
    result = {}
    for repeat, model in rows:
        repeat = int(repeat)
        if repeat in result:
            raise ValueError(f'Duplicate saved validation repeat: {repeat}')
        result[repeat] = _require_model(model, f'Saved validation model {repeat}')
    return result


def fit_and_cross_validate(data, saved):
    """Use prepared calibration rows/outer_fold labels and saved full-fit checks.

    data contains record_id, facility, source, head_m, height_m and outer_fold.
    saved accepts the model dictionary returned by load_height_inputs or the
    pooled_head_only_all key. The function checks required inputs before
    tuning and uses the supplied split assignments.
    """
    _require_columns(data, ['record_id', 'facility', 'source', 'head_m', 'height_m',
                            'outer_fold'], 'Height calibration')
    model = _pooled_reference(saved)
    for variant in VARIANTS:
        subset = data[~data.source.str.startswith('Wisconsin')] if variant == 'without_wisconsin' else data
        expected = 2737 if variant == 'without_wisconsin' else 5990
        if len(subset) != expected:
            raise ValueError(f'{variant} needs {expected} prepared calibration rows')
        if subset.outer_fold.isna().any() or set(subset.outer_fold) != set(range(5)):
            raise ValueError(f'{variant} needs prepared outer_fold labels 0 through 4')
    predict_pooled(model, data)
    saved = {'pooled_head_only_all': model}
    fulls, cvparts = {}, []
    for variant in VARIANTS:
        d = data[~data.source.str.startswith('Wisconsin')].copy() if variant == 'without_wisconsin' else data.copy()
        assert len(d) == (2737 if variant == 'without_wisconsin' else 5990)
        if variant=='without_wisconsin':assert not d.source.str.startswith('Wisconsin').any()
        mode='pooled_source_balanced' if variant=='equal_source' else 'pooled_facility_weighted'
        prm,_,scores=tune_pooled(d,mode);full=fit_pooled(d,mode,prm);fulls[variant]=full
        if variant=='pooled':
            assert np.allclose(predict_pooled(full,d),predict_pooled(saved['pooled_head_only_all'],d),atol=1e-6,rtol=1e-7)
        cv=[]
        for fold in range(5):
            tr,te=d[d.outer_fold.ne(fold)],d[d.outer_fold.eq(fold)]
            param,_,sc=tune_pooled(tr,mode);m=fit_pooled(tr,mode,param)
            z=te.copy();z['predicted_m']=predict_pooled(m,te);z['log_residual']=np.log(z.height_m/z.predicted_m);z['variant']=variant;cv.append(z)
        resid=pd.concat(cv,ignore_index=True).reset_index(drop=True);cvparts.append(resid)

    return fulls, pd.concat(cvparts, ignore_index=True)

def evaluate_saved_splits(cal, ledger, saved_models):
    """Evaluate the exact conditional residual law with saved disjoint splits/fits.

    saved_models accepts the supplied repeat/model JSON rows or a repeat-to-model
    dictionary. This adapter never tunes or fits; donors and tests are selected
    from ledger IDs.
    """
    _require_columns(cal, ['record_id', 'facility', 'source', 'head_m', 'height_m'],
                     'Height calibration')
    ledger = list(ledger)
    for audit in ledger:
        if not isinstance(audit, Mapping) or 'variant' not in audit:
            raise ValueError('Each interval split needs a variant field')
        if audit['variant'] == 'pooled':
            missing = sorted({'repeat', 'fit_ids', 'calibration_ids', 'test_ids'} - set(audit))
            if missing:
                raise ValueError(f'Pooled interval split is missing fields: {", ".join(missing)}')
    repeats = {int(audit['repeat']) for audit in ledger if audit['variant'] == 'pooled'}
    if not repeats:
        raise ValueError('Interval ledger needs at least one pooled split')
    saved_models = _split_model_map(saved_models)
    missing = sorted(repeats - set(saved_models))
    if missing:
        raise ValueError(f'Saved validation models are missing repeats: {missing}')
    parts = []
    for audit in ledger:
        if audit["variant"] != "pooled":
            continue
        repeat = int(audit["repeat"])
        fit_ids, donor_ids, test_ids = map(set, [audit["fit_ids"], audit["calibration_ids"],
                                                  audit["test_ids"]])
        intersections = {
            "fit_donor": len(fit_ids & donor_ids),
            "fit_test": len(fit_ids & test_ids),
            "donor_test": len(donor_ids & test_ids),
        }
        assert all(value == 0 for value in intersections.values())
        donors = cal[cal.facility.isin(donor_ids)].copy()
        test = cal[cal.facility.isin(test_ids)].copy()
        train = cal[cal.facility.isin(fit_ids)]
        assert set(test.facility).isdisjoint(donors.facility)
        split_model = saved_models[repeat]
        donors["log_residual"] = np.log(
            donors.height_m / predict_pooled(split_model, donors))
        clamped_head = np.clip(test.head_m.to_numpy(float),
                               train.head_m.min(), train.head_m.max())
        predicted = predict_pooled(split_model, test.assign(head_m=clamped_head))
        q, _ = conditional_quantiles(donors, clamped_head)
        candidate = test[["record_id", "facility", "source", "head_m", "height_m"]].copy()
        candidate["repeat"] = repeat
        candidate["method"] = "gaussian035_exact_inverse"
        candidate["lower_m"] = predicted * np.exp(q[:, 0])
        candidate["upper_m"] = predicted * np.exp(q[:, 2])
        candidate["covered"] = (
            (candidate.height_m.ge(candidate.lower_m) |
             np.isclose(candidate.height_m, candidate.lower_m, rtol=1e-12, atol=1e-12)) &
            (candidate.height_m.le(candidate.upper_m) |
             np.isclose(candidate.height_m, candidate.upper_m, rtol=1e-12, atol=1e-12)))
        parts.append(candidate)

    predictions = pd.concat(parts, ignore_index=True)
    return predictions, summarize_coverage(predictions)
