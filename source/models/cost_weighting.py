"""Monetary-observation weights and training-local normalization.

configure requires the complete prepared reference and monetary-weight ledger.
It installs the original partition/selector wrappers only when explicitly called.
"""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from . import cost_validation as m
from . import cost_tuning as engine
from .cost_tuning import read, js
PARTITION_FIT = m.Partition.fit
PARTITION_METADATA = m.Partition.metadata
SELECT = engine.select
REFERENCE = LEDGER = None
AUDITS = []

def configure(reference, ledger):
    """Set full-population references before tuning or complete-project bootstrap."""
    global REFERENCE, LEDGER
    if reference.record_id.duplicated().any() or ledger.record_id.duplicated().any():
        raise ValueError('Reference and ledger need unique record IDs')
    if set(reference.record_id) != set(ledger.record_id):
        raise ValueError('Reference and ledger populations differ')
    REFERENCE = reference.set_index('record_id', drop=False).copy()
    LEDGER = ledger.set_index('record_id', drop=False).copy()
    m.Partition.fit = classmethod(monetary_partition)
    m.Partition.metadata = monetary_metadata
    engine.select = monetary_select

def references():
    if REFERENCE is None or LEDGER is None:
        raise RuntimeError('Call configure with the complete prepared reference and monetary ledger first')
    return REFERENCE, LEDGER

def classify(fit,evidence):
    """Use explicit allocation facts, never source or grouped row count alone."""
    raw={r['project_group']:r for r in json.loads((evidence/'complete_raw_programme_membership.json').read_text())}
    context=read(evidence/'after_all_703.csv')
    financial={r['project_group']:r for r in json.loads((evidence/'changed_programme_financial_basis.json').read_text())}
    rows=[];observations=[]
    for group,part in fit.groupby('project_group',sort=True):
        text=(part.allocation_rule.fillna('')+' | '+part.allocation_method.fillna('')+' | '+part.allocation_status.fillna('')).str.lower()
        shared=text.str.contains('shared_total|shared project total|allocated in proportion|height_allocated|height_proportional_within|declared_height_weighted|analytical structural-height share|equal division',regex=True)
        independent=text.str.contains('individual_reported_cost|individually reported|independently_itemized|separately reported|separate_member_costs|not applicable: one-barrier cost|no allocation|no member allocation|one separately costed|single-barrier|individual reported programme cost',regex=True)

        n=None;basis='';member_ids=[];total=None
        if shared.all():
            if group in raw:
                entry=raw[group];member_ids=list(entry['source_ids'])
                if entry['complete_bookkeeping_count'] and len(member_ids)==entry['source_member_count']:
                    n=int(entry['source_member_count'])
                    basis='complete_raw_programme_membership.json: complete released analytical allocation membership'
            elif group=='EXT_CHC::G23_AST5':


                if part.programme_name.fillna('').str.contains('five-barrier programme',regex=False).all():
                    n=5;basis='programme_name explicitly identifies the five-barrier monetary allocation; two retained shares'
            else:
                full=context[context.project_group.eq(group)]
                totals=pd.to_numeric(part.programme_cost_usd_2020_before_allocation,errors='coerce')
                if totals.notna().all() and np.allclose(totals,totals.iloc[0],rtol=1e-12,atol=1e-6):
                    total=float(totals.iloc[0])


                    if len(full) and np.isclose(full.market_cost_usd_2020.sum(),total,rtol=1e-10,atol=1e-5):
                        n=len(full);member_ids=full.record_id.tolist()
                        basis='explicit shared allocation plus full after_all_703.csv membership conserving one stated monetary total'
            if n is not None:
                assert n>=len(part)
                if member_ids:assert set(part.record_id)<=set(member_ids)
                if group in financial:total=float(financial[group]['standardized_total_usd_2020'])
                if total is None:
                    values=pd.to_numeric(part.programme_cost_usd_2020_before_allocation,errors='coerce')
                    if values.notna().all() and np.allclose(values,values.iloc[0],rtol=1e-12,atol=1e-6):total=float(values.iloc[0])
                if total is not None:
                    assert part.market_cost_usd_2020.sum()<=total*(1+1e-9)
                for r in part.itertuples():
                    rows.append({'record_id':r.record_id,'project_group':group,'class':'B',
                        'monetary_observation_id':'shared::'+group,'n_total':n,'raw_weight':1/n,
                        'classification_basis':basis,'inherited_primary_weight':float(r.primary_weight),
                        'source_family':'Duda-derived' if r.source_set=='U.S. Duda' else 'additional-source'})
                observations.append({'monetary_observation_id':'shared::'+group,'project_group':group,
                    'n_total':n,'retained_members':len(part),'nonfitting_allocated_members':n-len(part),
                    'complete_member_ids':member_ids,'raw_fitting_weight_total':len(part)/n,
                    'raw_nonfitting_weight_total':(n-len(part))/n,'conceptual_total':1.,
                    'common_total_usd_2020':total,'basis':basis,
                    'membership_scope':'Existing financial allocation, not an assertion of independently verified complete physical removals'})
                continue
        for r in part.itertuples():
            idx=part.index[part.record_id.eq(r.record_id)][0]
            if not shared.loc[idx] and independent.loc[idx]:
                category='C' if len(part)>1 else 'A';weight=1.
                reason='Explicit separately reported/nonallocated cost metadata; project grouping controls dependence only'
                obs='independent::'+str(r.record_id)
            else:
                category='D';weight=float(r.primary_weight)
                reason='Existing metadata does not establish independent cost or complete shared monetary membership; inherited weight preserved'
                obs='ambiguous::'+str(r.record_id)
            rows.append({'record_id':r.record_id,'project_group':group,'class':category,
                'monetary_observation_id':obs,'n_total':1 if category!='D' else None,
                'raw_weight':weight,'classification_basis':reason,'inherited_primary_weight':float(r.primary_weight),
                'source_family':'Duda-derived' if r.source_set=='U.S. Duda' else 'additional-source'})
    ledger=pd.DataFrame(rows).set_index('record_id').loc[fit.record_id].reset_index()
    assert ledger.record_id.is_unique and len(ledger)==len(fit)
    assert ledger.loc[ledger['class'].isin(['A','C']),'raw_weight'].eq(1).all()
    assert all(o['raw_fitting_weight_total']<=1 and np.isclose(o['raw_fitting_weight_total']+o['raw_nonfitting_weight_total'],1) for o in observations)
    return ledger,observations


def normalized(frame,reference,ledger):
    original=reference.loc[frame.record_id]
    selected=ledger.loc[frame.record_id]
    assert np.array_equal(frame.project_group.to_numpy(),original.project_group.to_numpy())
    raw=selected.raw_weight.to_numpy(float)
    inherited=original.primary_weight.to_numpy(float)
    constant=float(inherited.sum()/raw.sum());weights=raw*constant
    assert np.isclose(weights.sum(),inherited.sum(),rtol=1e-14,atol=1e-10)
    assert np.allclose(weights/raw,constant,rtol=1e-14,atol=1e-12)
    by=[]
    for field in ['source_family','class']:
        for value in sorted(selected[field].unique()):
            take=selected[field].eq(value).to_numpy()
            by.append({'field':field,'value':value,'records':int(take.sum()),
                'projects':int(original.loc[take,'project_group'].nunique()),
                'raw_weight_total':float(raw[take].sum()),'normalized_weight_total':float(weights[take].sum()),
                'inherited_weight_total':float(inherited[take].sum())})
    pairs=list(zip(frame.record_id.tolist(),map(float,weights)))
    audit={'formula':'w_i(T) = c_T * raw_weight_i; c_T = inherited_weight_sum(T)/raw_weight_sum(T)',
        'records':len(frame),'projects':int(frame.project_group.nunique()),'raw_weight_total':float(raw.sum()),
        'inherited_weight_total':float(inherited.sum()),'common_scaling_constant':constant,
        'normalized_weight_total':float(weights.sum()),'group_totals':by,
        'record_weights_sha256':hashlib.sha256(json.dumps(pairs,separators=(',',':')).encode()).hexdigest(),
        'complete_monetary_membership_denominators_fixed_before_splits':True,
        'nonfitting_shares_not_renormalized':True}
    return weights,audit


def monetary_partition(cls, frame):
    reference, ledger = references()
    weights, audit = normalized(frame, reference, ledger)
    changed = frame.copy()
    changed["primary_weight"] = weights
    part = PARTITION_FIT(changed)
    part.monetary_weight_normalization = audit
    AUDITS.append(audit)
    return part


def monetary_metadata(self):
    data = PARTITION_METADATA(self)
    data["weight_normalization"] = self.monetary_weight_normalization
    data["training_primary_weights"] = self.training.primary_weight.astype(float).tolist()
    return data


def monetary_select(training, mapdir, destination):
    reference, ledger = references()
    weights, audit = normalized(training, reference, ledger)
    changed = training.copy()
    changed["primary_weight"] = weights
    selected, info = SELECT(changed, mapdir, destination)
    js(destination / "scoring_weights.json", dict(**audit, record_ids=changed.record_id.tolist(), scoring_weights=weights.tolist()))
    return selected, info
