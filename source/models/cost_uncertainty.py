"""Complete-project cost bootstrap and saved-fit height substitution.

Call cost_weighting.configure(reference, ledger) before constructing FastCandidate.
The fit penalty list is an explicit input; no penalty is reselected by this class.
"""
from __future__ import annotations
from types import SimpleNamespace
import warnings
import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from . import cost_validation
from . import cost_weighting
r = SimpleNamespace(m=cost_validation)
deployment = r
class FastCandidate:
 def __init__(self,fit,target,alphas,draw):
  groups={k:g for k,g in fit.groupby('project_group',sort=True)};names=np.array(sorted(groups),dtype=object)
  rng=np.random.default_rng(np.random.SeedSequence([20260905,90,int(draw)]));chosen=rng.choice(names,size=len(names),replace=True)
  sample=pd.concat([groups[k] for k in chosen],ignore_index=True)
  part=r.m.Partition.fit(sample);bounded=target.copy();bounded[r.m.base.PREDICTORS]=r.m.base.bounded_inputs(bounded,part.limits)
  self.parts=[];non=[];self.warnings=0;self.max_iter=0
  for a in alphas:
   with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter('always',ConvergenceWarning)
    model=r.m.base.fit_huber(part.basis,part.training,a,'primary_weight');projection=r.m.AdditiveMonotoneProjection.fit(model,part.basis,part.training,r.m.MONOTONE)
   self.warnings+=sum(issubclass(w.category,ConvergenceWarning) for w in caught);self.max_iter=max(self.max_iter,int(model.n_iter_))
   assert all((np.diff(c.projected)>=-1e-10).all() for c in projection.components.values())
   comp=projection.components['structural_height_m'];self.parts.append(comp)
   non.append(projection.predict_log(bounded)-comp.contribution(bounded.structural_height_m.to_numpy()))
  self.non=np.mean(non,axis=0);self.factor=target.construction_multiplier_central.to_numpy();self.hbounds=part.limits.structural_height_m.to_numpy();self.unique_projects=len(set(chosen))
 def predict(self,h):
  safe=np.clip(np.nan_to_num(h,nan=0.),*self.hbounds)
  return np.exp(self.non+np.mean([p.contribution(safe) for p in self.parts],axis=0))*self.factor


class CentralA11Evaluator:
    """Fast height substitution into the exact saved ensemble, without fitting."""
    def __init__(self, bundle, target, deployment):
        bounded = target.copy()
        bounded[deployment.m.base.PREDICTORS] = deployment.m.base.bounded_inputs(bounded, bundle["limits"])
        self.parts = []; non = []
        for member in bundle["members"]:
            comp = member.components["structural_height_m"]
            self.parts.append(comp)
            non.append(member.predict_log(bounded) - comp.contribution(bounded.structural_height_m.to_numpy()))
        self.non = np.mean(non, axis=0)
        self.factor = target.construction_multiplier_central.to_numpy()
        self.bounds = bundle["limits"].structural_height_m.to_numpy()

    def predict(self, height):
        h = np.clip(np.nan_to_num(height, nan=0.), *self.bounds)
        return np.exp(self.non + np.mean([part.contribution(h) for part in self.parts], axis=0)) * self.factor


_bootstrap_init = FastCandidate.__init__

def _configured_bootstrap_init(self, fit, target, alphas, draw):
    cost_weighting.references()
    _bootstrap_init(self, fit, target, alphas, draw)

FastCandidate.__init__ = _configured_bootstrap_init
