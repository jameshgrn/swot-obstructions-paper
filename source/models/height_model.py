"""Pooled monotone structural-height fitting and facility-group tuning."""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.optimize import lsq_linear
from sklearn.model_selection import GroupKFold
from .height_basis import PARAMS, design, weights
SEED = 20260911
SHRINK = [.1, 10., 1000.]
def serial(v):
    if isinstance(v,np.ndarray):return v.tolist()
    if isinstance(v,np.generic):return v.item()
    raise TypeError(type(v))


def fitting_weights(d,balanced):
    w=weights(d)
    if balanced:
        for source in sorted(d.source.unique()):
            take=d.source.eq(source).to_numpy();w[take]/=w[take].sum()
        w*=d.facility.nunique()/w.sum()
    return w


def fit_pooled(d,mode,param,shrink=None):
    x=np.log(d.head_m.to_numpy());y=np.log(d.height_m.to_numpy())
    k,alpha=param;knots=np.linspace(x.min(),x.max(),k+1);b=design(x,knots)
    sources=sorted(d.source.unique());partial=mode=='partial_source_balanced'
    if partial:
        onehot=np.column_stack([d.source.eq(s).to_numpy().astype(float) for s in sources]);b=np.column_stack([b,onehot])
    penalty=np.zeros((k-1,b.shape[1]));delta=np.diff(knots)
    for i in range(k-1):penalty[i,i+1]=-1/delta[i];penalty[i,i+2]=1/delta[i+1]
    penalties=[np.sqrt(alpha)*penalty]
    if partial:
        ridge=np.zeros((len(sources),b.shape[1]));ridge[:,-len(sources):]=np.eye(len(sources));penalties.append(np.sqrt(shrink)*ridge)
    sw=np.sqrt(fitting_weights(d,mode!='pooled_facility_weighted'))
    allpenalty=np.vstack(penalties)
    lower=np.r_[-np.inf,np.zeros(k),np.full(len(sources),-np.inf) if partial else []]
    result=lsq_linear(np.vstack([b*sw[:,None],allpenalty]),np.r_[y*sw,np.zeros(len(allpenalty))],bounds=(lower,np.full(b.shape[1],np.inf)),tol=1e-9)
    assert result.success,result.message
    return dict(mode=mode,param=param,shrink=shrink,knots=knots,beta=result.x,sources=sources,partial=partial)


def predict_pooled(m,d,use_source=True):
    k=m['param'][0];b=design(np.log(d.head_m.to_numpy()),np.asarray(m['knots']));beta=np.asarray(m['beta'])
    y=b@beta[:k+1]
    if m['partial'] and use_source:
        offsets=dict(zip(m['sources'],beta[k+1:]));y+=d.source.map(offsets).fillna(0).to_numpy()
    result=np.exp(y);assert np.isfinite(result).all() and (result>0).all()
    return result


def tune_pooled(d,mode):
    folds=list(GroupKFold(4,shuffle=True,random_state=SEED).split(d,groups=d.facility))
    grid=[(param,shrink) for param in PARAMS for shrink in (SHRINK if mode=='partial_source_balanced' else [None])]
    scores=[]
    for param,shrink in grid:
        pred=np.zeros(len(d))
        for tr,te in folds:pred[te]=predict_pooled(fit_pooled(d.iloc[tr],mode,param,shrink),d.iloc[te])
        scores.append(float(np.average(np.abs(np.log(pred/d.height_m.to_numpy())),weights=fitting_weights(d,mode!='pooled_facility_weighted'))))
    best=int(np.argmin(scores));return (*grid[best],scores)
