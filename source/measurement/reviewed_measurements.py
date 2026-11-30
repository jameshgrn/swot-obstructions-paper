"""Geometry-supported re-extraction and coherent-pool replacement primitives."""
from __future__ import annotations

import math
import numpy as np
import pandas as pd


def distance(a, b, site):
    return math.hypot((a['lon']-b['lon'])*111195*math.cos(math.radians(site['lat'])),
                      (a['lat']-b['lat'])*111195)

def project(point, site):
    nodes = {n['id']: n for n in site['nodes']}
    sx, sy = 111195*math.cos(math.radians(site['lat'])), 111195
    options = []
    for ui, di in site['segments']:
        u, d = nodes[ui], nodes[di]
        ux, uy = (u['lon']-point['lon'])*sx, (u['lat']-point['lat'])*sy
        vx, vy = (d['lon']-u['lon'])*sx, (d['lat']-u['lat'])*sy
        t = min(1, max(0, -(ux*vx+uy*vy)/(vx*vx+vy*vy)))
        options.append(dict(x=u['x']+t*(d['x']-u['x']),
                            lon=u['lon']+t*(d['lon']-u['lon']),
                            lat=u['lat']+t*(d['lat']-u['lat']),
                            distance=math.hypot(ux+t*vx, uy+t*vy)))
    return min(options, key=lambda p: p['distance']) if options else None

def candidate(p, anchor, buffer, site):
    if anchor is None or anchor['distance'] > 150 or abs(anchor['x']) > 500:
        return None, 'crossing_outside_route_scope'
    nodes = {n['id']: n for n in site['nodes']}
    valid = [v for v in p['obs'] if v['ok'] and v['v'] is not None
             and nodes[v['id']]['route'] and abs(nodes[v['id']]['x']-anchor['x']) <= 500]
    ups = [v for v in valid if nodes[v['id']]['x'] < anchor['x']-buffer-1e-8]
    dns = [v for v in valid if nodes[v['id']]['x'] > anchor['x']+buffer+1e-8]
    if not ups or not dns:
        return None, 'no_quality_upstream' if not ups else 'no_quality_downstream'
    up = max(ups, key=lambda v: nodes[v['id']]['x'])
    dn = min(dns, key=lambda v: nodes[v['id']]['x'])
    u, d = nodes[up['id']], nodes[dn['id']]
    gap, chord = d['x']-u['x'], distance(u, d, site)
    if gap > 600 or chord > 600:
        return None, 'pair_span_exceeds_600m'
    return dict(up=up['id'], dn=dn['id'], head=up['v']-dn['v'],
                gap=gap, chord=chord), 'available'

def source_observations(raw):
    raw_ok = np.isfinite(raw.wse) & raw.wse.abs().lt(10000)
    sm_ok = np.isfinite(raw.wse_sm) & raw.wse_sm.abs().lt(10000)
    ice = raw.ice_clim_f.fillna(99).le(1)
    rq, sq = raw.node_q.fillna(99).le(1), raw.wse_sm_q.fillna(99).le(1)
    leg = (raw.dark_frac.fillna(99).le(.5) & raw.xtrk_dist.abs().between(10000, 60000)
           & raw.xovr_cal_q.fillna(99).le(1) & raw.partial_f.fillna(99).le(0))
    raw = raw.assign(
        ok=ice & ((raw.rung.eq('R1') & sm_ok & sq) | (raw.rung.eq('R2') & raw_ok & rq)
                  | (raw.rung.eq('R3') & raw_ok & rq & leg) | (raw.rung.eq('R4') & (raw_ok | sm_ok))),
        value=np.where(raw.rung.eq('R1') | (raw.rung.eq('R4') & sm_ok), raw.wse_sm, raw.wse),
        raw_base_ok=raw_ok & ice & rq, sm_base_ok=sm_ok & ice & sq)
    keys = ['dl_grod_id', 'acquisition_granule', 'node_id']

    fields = ['rung', 'wse', 'wse_sm', 'ice_clim_f', 'node_q', 'wse_sm_q',
              'dark_frac', 'xtrk_dist', 'xovr_cal_q', 'partial_f']
    assert raw.groupby(keys)[fields].nunique(dropna=False).le(1).all().all()
    raw = raw.drop_duplicates(keys).copy()
    raw.loc[~np.isfinite(raw.value) | raw.value.abs().ge(10000), 'value'] = np.nan
    return raw.set_index(keys)

def rejected(values):
    values = np.asarray(values, float)
    center = np.median(values, axis=-1, keepdims=True)
    mad = np.median(np.abs(values-center), axis=-1, keepdims=True)
    return (np.abs(values-center) > 3*1.4826*mad) & (mad > 0) & (values.shape[-1] >= 5)

def coherent_pool_wse(obs, retained_obs_ids):
    """Area-weight explicitly reviewed coherent Observed components."""
    selected = obs[obs.obs_id.isin(retained_obs_ids)].copy()
    assert set(selected.obs_id) == set(retained_obs_ids)
    assert selected.quality_f.between(0, 1).all()
    assert selected.wse_std.between(0, 3).all()
    assert selected.area_total.ge(.01).all()
    selected['pool_weight'] = selected.area_total / selected.area_total.sum()
    pool = float((selected.pool_weight * selected.wse).sum())
    return pool

def fixed_pair_heads(passes, obs, pairs):
    """Keep valid original brackets and use only the supplied reviewed fixed nodes."""
    keys = ["dl_grod_id", "acquisition_granule"]
    q=passes.merge(pairs,on='dl_grod_id',validate='many_to_one')
    for side in ['upstream','downstream']:
        z=obs[keys+['node_id','ok','value']].rename(columns={'node_id':f'fixed_{side}_node_id','ok':side+'_quality_ok','value':side+'_wse_m'})
        q=q.merge(z,on=keys+[f'fixed_{side}_node_id'],how='left',validate='one_to_one')
    available=q.upstream_quality_ok.fillna(False)&q.downstream_quality_ok.fillna(False)
    q['fixed_pair_head_m']=(q.upstream_wse_m-q.downstream_wse_m).where(available)
    preserve=q.old_gate & q.old_geometry.eq('brackets')
    repair=q.old_geometry.isin(['both_upstream','both_downstream'])
    q['test_head_m']=np.where(preserve,q.original_pre_retention_head_m,np.where(repair,q.fixed_pair_head_m,np.nan))
    q['test_selection']=np.select([preserve,repair&available],['preserve_original_bracket','fixed_outer_bracket'],default='unresolved_or_missing_fixed_support')
    q['test_retained']=False;summaries=[]
    for i,g in q.groupby('dl_grod_id'):
        usable=g.test_head_m.notna()&np.isfinite(g.test_head_m)&g.test_head_m.abs().le(1000)
        h=g.loc[usable,'test_head_m'];center=h.median();mad=(h-center).abs().median()
        keep=usable if len(h)<5 or mad==0 else usable&g.test_head_m.sub(center).abs().le(3*1.4826*mad)
        q.loc[g.index,'test_retained']=keep
    return q

def conditional_crossing_series(obs, nodes, anchors, current, original, buffer_m=0):
    """Re-extract crossing support while preserving accepted original brackets.

    Apply only to an explicitly reviewed input frame. The 0 m selection and
    fixed reviewed pairs are the adopted replacement paths.
    """
    import duckdb
    with duckdb.connect() as c:
        for name, frame in [('obs',obs),('nodes',nodes),('anchors',anchors),('current',current),('original',original)]:
            c.register(name, frame)
        c.execute('''CREATE TEMP TABLE original_gated AS SELECT *,
          upstream_node_count>=1 AND downstream_node_count>=1 AND isfinite(drop_m) AND abs(drop_m)<=1000
          AND (upstream_node_count=1 OR (isfinite(upstream_slope_m_per_m) AND upstream_slope_m_per_m<=.1))
          AND (downstream_node_count=1 OR (isfinite(downstream_slope_m_per_m) AND downstream_slope_m_per_m>=-.1)) AS old_gate
          FROM original''')
        old_retained=c.execute('''WITH centers AS (SELECT *,median(drop_m) OVER(PARTITION BY dl_grod_id) AS center,
          count(*) OVER(PARTITION BY dl_grod_id) AS n FROM original_gated WHERE old_gate),
          dispersion AS (SELECT *,median(abs(drop_m-center)) OVER(PARTITION BY dl_grod_id) AS mad FROM centers)
          SELECT dl_grod_id,acquisition_granule,drop_m FROM dispersion WHERE n<5 OR mad=0 OR abs(drop_m-center)<=3*1.4826*mad''').fetchdf()
        oldcheck=current.merge(old_retained,on=['dl_grod_id','acquisition_granule'],how='outer',indicator=True)
        assert len(oldcheck)==55212 and oldcheck._merge.eq('both').all() and oldcheck.drop_m_x.eq(oldcheck.drop_m_y).all()
        c.execute('''CREATE TEMP TABLE original_geometry AS SELECT o.*,CASE
          WHEN u.node_id IS NULL OR d.node_id IS NULL THEN 'missing_reference'
          WHEN u.route_role='current_only' OR d.route_role='current_only' THEN 'outside_route'
          WHEN u.x_downstream_m<a.crossing_x_m-1e-8 AND d.x_downstream_m>a.crossing_x_m+1e-8 THEN 'brackets'
          WHEN greatest(u.x_downstream_m,d.x_downstream_m)<a.crossing_x_m-1e-8 THEN 'both_upstream'
          WHEN least(u.x_downstream_m,d.x_downstream_m)>a.crossing_x_m+1e-8 THEN 'both_downstream'
          ELSE 'unresolved' END AS old_geometry
          FROM original_gated o JOIN anchors a USING(dl_grod_id)
          LEFT JOIN nodes u ON u.dl_grod_id=o.dl_grod_id AND u.node_id=o.upstream_node_id
          LEFT JOIN nodes d ON d.dl_grod_id=o.dl_grod_id AND d.node_id=o.downstream_node_id''')
        c.execute('''CREATE TEMP TABLE candidate_obs AS SELECT o.*,n.x_downstream_m,n.x,n.y,a.crossing_x_m,a.dl_grod_lat
          FROM obs o JOIN nodes n USING(dl_grod_id,node_id) JOIN anchors a USING(dl_grod_id)
          WHERE o.ok AND n.route_role!='current_only' AND abs(n.x_downstream_m-a.crossing_x_m)<=500''')
        shared_summaries=[];retention_summaries=[]
        for b in [buffer_m]:
            c.execute(f'''CREATE OR REPLACE TEMP TABLE candidate AS WITH selected AS (
              SELECT dl_grod_id,acquisition_granule,any_value(dl_grod_lat) AS latitude,
              arg_max(struct_pack(id:=node_id,v:=value,along:=x_downstream_m,lon:=x,lat:=y),x_downstream_m)
                FILTER(WHERE x_downstream_m<crossing_x_m-{b}-1e-8) AS u,
              arg_min(struct_pack(id:=node_id,v:=value,along:=x_downstream_m,lon:=x,lat:=y),x_downstream_m)
                FILTER(WHERE x_downstream_m>crossing_x_m+{b}+1e-8) AS d
              FROM candidate_obs GROUP BY 1,2)
              SELECT dl_grod_id,acquisition_granule,u.id AS candidate_upstream_node_id,d.id AS candidate_downstream_node_id,
                u.v-d.v AS candidate_head_m FROM selected WHERE u IS NOT NULL AND d IS NOT NULL AND d.along-u.along<=600
                AND pow((d.lon-u.lon)*111195*cos(radians(latitude)),2)+pow((d.lat-u.lat)*111195,2)<=360000''')
            c.execute('''CREATE OR REPLACE TEMP TABLE conditional AS SELECT
              coalesce(o.dl_grod_id,p.dl_grod_id) AS dl_grod_id,coalesce(o.acquisition_granule,p.acquisition_granule) AS acquisition_granule,
              o.rung,o.drop_m AS original_pre_retention_head_m,o.old_gate,o.old_geometry,p.candidate_head_m,
              p.candidate_upstream_node_id,p.candidate_downstream_node_id,
              CASE WHEN o.old_geometry='brackets' AND o.old_gate THEN o.drop_m
                WHEN o.old_geometry IN ('both_upstream','both_downstream') OR o.dl_grod_id IS NULL THEN p.candidate_head_m
                ELSE NULL END AS conditional_head_m,
              CASE WHEN o.old_geometry='brackets' AND o.old_gate THEN 'preserve_original_bracket'
                WHEN o.old_geometry='brackets' THEN 'original_bracket_failed_original_quality'
                WHEN o.old_geometry IN ('both_upstream','both_downstream') THEN 'crossing_repair'
                WHEN o.dl_grod_id IS NULL THEN 'new_date_without_original_pair'
                ELSE 'unresolved_original_geometry' END AS selection_status
              FROM original_geometry o FULL OUTER JOIN candidate p USING(dl_grod_id,acquisition_granule)''')
            c.execute('''CREATE OR REPLACE TEMP TABLE retained AS WITH centers AS (
              SELECT *,median(conditional_head_m) OVER(PARTITION BY dl_grod_id) AS center,
                count(*) OVER(PARTITION BY dl_grod_id) AS n_before_mad
                FROM conditional WHERE isfinite(conditional_head_m) AND abs(conditional_head_m)<=1000),
              dispersion AS (SELECT *,median(abs(conditional_head_m-center)) OVER(PARTITION BY dl_grod_id) AS mad FROM centers)
              SELECT *,n_before_mad<5 OR mad=0 OR abs(conditional_head_m-center)<=3*1.4826*mad AS retained
              FROM dispersion''')
            c.execute('''CREATE OR REPLACE TEMP TABLE pass_audit AS SELECT x.*,r.center,r.mad,r.n_before_mad,
              coalesce(r.retained,FALSE) AS candidate_retained,t.drop_m AS original_retained_head_m,
              t.acquisition_granule IS NOT NULL AS originally_retained,
              coalesce(o.t_start,regexp_extract(x.acquisition_granule,'([0-9]{8}T[0-9]{6})',1)) AS acquisition_start
              FROM conditional x LEFT JOIN retained r USING(dl_grod_id,acquisition_granule)
              LEFT JOIN current t USING(dl_grod_id,acquisition_granule)
              LEFT JOIN original o USING(dl_grod_id,acquisition_granule)''')
        return c.execute('SELECT * FROM pass_audit').fetchdf()
