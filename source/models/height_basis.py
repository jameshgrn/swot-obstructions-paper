"""Facility weights and the log-head spline basis."""
from __future__ import annotations
import numpy as np
PARAMS = [(k, a) for k in [4, 6, 8] for a in [.01, .1, 1., 10.]]
def weights(d):return 1/d.groupby('facility').facility.transform('size').to_numpy()


def design(x,knots):
    v=(np.asarray(x)[:,None]-knots[:-1])/np.diff(knots)
    v=np.clip(v,0,1)
    v[:,0]=np.where(x<knots[0],(x-knots[0])/(knots[1]-knots[0]),v[:,0])
    v[:,-1]=np.where(x>knots[-1],1+(x-knots[-1])/(knots[-1]-knots[-2]),v[:,-1])
    return np.column_stack([np.ones(len(x)),v])
