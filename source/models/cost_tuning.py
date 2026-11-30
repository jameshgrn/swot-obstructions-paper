"""Fit/tune tasks against explicit saved training, held-out and inner maps.

Call configure(run_root, project_root) with prepared inputs before run_task.
Nothing fits or writes on import.
"""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import pickle
import time
import warnings
import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_limits
from . import cost_validation as m
W = ROOT = None

def read(path):
    return pd.read_csv(path, keep_default_na=False, na_values=[''], float_precision='round_trip')

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def js(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')

def configure(run_root, project_root):
    """Supply prepared inputs; completion model paths are relative to run_root.

    The run directory may be outside project_root.
    """
    global W, ROOT
    run = Path(run_root).resolve()
    required = ['evidence/candidate_fit.csv', 'evidence/monetary_observation_weights.csv',
                'protocol.json', 'split_maps/tasks.csv']
    missing = [str(run / path) for path in required if not (run / path).is_file()]
    if missing:
        raise FileNotFoundError('Prepared model inputs are required: ' + ', '.join(missing))
    from . import cost_weighting
    cost_weighting.configure(read(run / required[0]), read(run / required[1]))
    W, ROOT = run, Path(project_root).resolve()

def select(training, mapdir, dest):
    dest.mkdir(parents=True,exist_ok=False)
    train=training[m.TRAIN_COLUMNS].reset_index(drop=True)
    maps=read(mapdir/'inner_assignments.csv')
    predictions=np.full((25,5,len(train)),np.nan)
    telemetry=[]; audits=[]; started=time.perf_counter()
    for repeat in range(5):
        assignment=maps.loc[maps.repeat.eq(repeat)].set_index('record_id').fold
        assert set(assignment.index)==set(train.record_id)
        fold_values=train.record_id.map(assignment).to_numpy()
        for fold in range(10):
            held=np.flatnonzero(fold_values==fold); fitting=np.flatnonzero(fold_values!=fold)
            part=m.Partition.fit(train.iloc[fitting]); features=m.feature_only(train.iloc[held])
            m.assert_disjoint(part.training,features)
            audit=part.metadata(); audit.update(repeat=repeat,fold=fold,held_ids=features.record_id.tolist(),held_projects=sorted(features.project_group.unique()),outcome_access='held outcomes only in loss scorer after predictions')
            audits.append(audit)
            for ai,alpha in enumerate(m.base.ALPHAS):
                values,info=part.predict_member(float(alpha),features)
                predictions[ai,repeat,held]=values
                telemetry.append({'inner_repeat':repeat,'inner_fold':fold,**info})
    assert np.isfinite(predictions).all()
    residual=predictions-np.log(train.cost_usd_2020.to_numpy())[None,None,:]
    losses=np.average(residual**2,axis=2,weights=train.primary_weight)
    selected,summary=m.one_se_selection(losses)
    summary.to_csv(dest/'alpha_summary.csv',index=False)
    pd.DataFrame([{'alpha':float(a),'repeat':r,'weighted_squared_log_error':float(losses[i,r])} for i,a in enumerate(m.base.ALPHAS) for r in range(5)]).to_csv(dest/'repeat_losses.csv',index=False)
    pd.DataFrame(telemetry).to_csv(dest/'fit_telemetry.csv',index=False)
    np.savez_compressed(dest/'inner_oof_log_predictions.npz',record_ids=train.record_id.to_numpy(str),alphas=m.base.ALPHAS,predictions=predictions)
    js(dest/'partition_audits.json',{'partitions':audits})
    info={'selected_alphas':selected,'fits':len(telemetry),'elapsed_seconds':time.perf_counter()-started,
        'convergence_warnings':sum(d['convergence_warnings'] for d in telemetry),
        'minimum_at_grid_boundary':bool(summary.iloc[[0,-1]].minimum_error_alpha.any()),
        'frozen_inner_map_sha256':sha(mapdir/'inner_assignments.csv')}
    js(dest/'selection.json',info)
    return selected,info


def run_task(task):
    if W is None or ROOT is None:
        raise RuntimeError("Call configure with the prepared run and project directories first")
    name=task['task']; mapdir=W/'split_maps'/name
    dest=W/'final_model' if task['kind']=='final' else W/'evaluation'/name
    complete=dest/'COMPLETE.json'
    if complete.exists(): return json.loads(complete.read_text())

    if (dest/'selection').exists() or (dest/'model.pkl').exists(): raise RuntimeError('Incomplete prior task requires inspection: '+name)
    dest.mkdir(parents=True,exist_ok=True)
    fit=read(W/'evidence/candidate_fit.csv').set_index('record_id',drop=False)
    trainids=read(mapdir/'training.csv').record_id.tolist(); heldids=read(mapdir/'heldout.csv').record_id.tolist()
    train=fit.loc[trainids].reset_index(drop=True); test=fit.loc[heldids].reset_index(drop=True)
    m.assert_disjoint(train,test)
    selected,info=select(train,mapdir,dest/'selection')
    part=m.Partition.fit(train); members=[]; logs=[]; telemetry=[]
    features=m.feature_only(test); bounded=features.copy()
    if len(features): bounded[m.base.PREDICTORS]=m.base.bounded_inputs(features,part.limits)
    for alpha in selected:
        started=time.perf_counter()
        with warnings.catch_warnings(record=True) as caught,threadpool_limits(limits=1):
            warnings.simplefilter('always',ConvergenceWarning)
            model=m.base.fit_huber(part.basis,part.training,alpha,'primary_weight')
            projection=m.AdditiveMonotoneProjection.fit(model,part.basis,part.training,m.MONOTONE)
        for component in projection.components.values(): assert np.all(np.diff(component.projected)>=-1e-10)
        members.append(projection)
        if len(features): logs.append(projection.predict_log(bounded))
        telemetry.append({'alpha':alpha,'iterations':int(model.n_iter_),'elapsed_seconds':time.perf_counter()-started,
            'convergence_warnings':sum(issubclass(c.category,ConvergenceWarning) for c in caught)})
    metadata=part.metadata(); metadata.update(task=name,kind=task['kind'],held_ids=heldids,
        held_projects=sorted(test.project_group.unique()),selected_alphas=selected,
        frozen_evidence_sha256=sha(W/'evidence/candidate_fit.csv'),protocol_sha256=sha(W/'protocol.json'),
        training_map_sha256=sha(mapdir/'training.csv'),heldout_map_sha256=sha(mapdir/'heldout.csv'),
        training_weights=part.training[['record_id','primary_weight']].to_dict('records'),
        construction_multipliers=fit[['record_id','fit_country','construction_multiplier_central']].to_dict('records'),
        outcome_access='test outcomes excluded from preprocessing, tuning and fit; used only after predictions for scoring',anchor='NONE')
    bundle={'members':members,'limits':part.limits,'alphas':selected,'metadata':metadata,'anchor':'NONE'}
    model_path=dest/('candidate_model.pkl' if task['kind']=='final' else 'model.pkl')
    with model_path.open('xb') as fp: pickle.dump(bundle,fp,protocol=pickle.HIGHEST_PROTOCOL)
    js(dest/'model_metadata.json',metadata)
    pd.DataFrame(telemetry).to_csv(dest/'refit_telemetry.csv',index=False)
    if len(test):
        values=np.mean(logs,axis=0); assert np.isfinite(values).all()
        table=m.errors(test,values,int(task['repeat']),int(task['fold']))
        table['structural_height_m']=test.structural_height_m.to_numpy()
        table.to_csv(dest/'record_errors.csv',index=False)

        with model_path.open('rb') as fp: restored=pickle.load(fp)
        check=np.mean([p.predict_log(bounded) for p in restored['members']],axis=0)
        assert np.array_equal(check,values)
    result={'task':name,'kind':task['kind'],'training_records':len(train),'heldout_records':len(test),
        'selected_alphas':selected,'convergence_warnings_inner':info['convergence_warnings'],
        'convergence_warnings_refit':sum(d['convergence_warnings'] for d in telemetry),
        'minimum_at_grid_boundary':info['minimum_at_grid_boundary'],'model_path':str(model_path.relative_to(W)),
        'model_path_base':'run_root',
        'model_sha256':sha(model_path),'saved_model_reproduces_heldout_predictions':True if len(test) else None}
    js(complete,result)
    return result


def run_configured_task(task):
    """Include the recorded monetary-normalization audit checks for a task."""
    from . import cost_weighting
    if W is None or ROOT is None:
        raise RuntimeError('Call configure with the prepared run and project directories first')
    cost_weighting.AUDITS.clear()
    result = run_task(task)
    destination = W / ('final_model' if task['kind'] == 'final' else 'evaluation/' + task['task'])
    if cost_weighting.AUDITS:
        assert len(cost_weighting.AUDITS) == 51
        assert result['convergence_warnings_inner'] == result['convergence_warnings_refit'] == 0
        js(destination / 'training_weight_normalizations.json',
           dict(task=task['task'], partitions=cost_weighting.AUDITS))
    return result
