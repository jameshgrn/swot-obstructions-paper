"""Nearest-node RiverSP extraction and coverage-recovery SQL.

SQL relations are supplied explicitly. Apply screening.policy_b_keep after
extraction so one-node sides receive the adopted symmetric treatment."""
from __future__ import annotations

import duckdb


RIVER_RUNGS_SQL = r"""
SELECT * FROM (VALUES
  ('R1','core_smooth'),('R2','raw_recovery'),('R3','legacy'),('R4','dark_water')
) AS x(rung,tier)
"""

RIVER_PASSES_SQL = r"""
WITH expanded AS (
  SELECT o.dl_grod_id, o.riversp_granule AS acquisition_granule,
         o.observation_time_seconds_since_2000, o.cycle, o.pass, o.t_start, o.continent,
         r.rung, r.tier, o.node_id, o.reach_id, o.route_rel_dist_m,
         abs(o.route_rel_dist_m) AS node_distance_m,
         CASE
           WHEN g.geometry_mode='boundary' AND g.obstruction_break_endpoint='downstream' AND o.reach_id=g.snapped_reach_id THEN 'upstream'
           WHEN g.geometry_mode='boundary' AND g.obstruction_break_endpoint='upstream' AND o.reach_id=g.snapped_reach_id THEN 'downstream'
           WHEN g.geometry_mode='boundary' AND o.side IN ('upstream','upstream_pool') THEN 'upstream'
           WHEN g.geometry_mode='boundary' AND o.side='downstream' THEN 'downstream'
           WHEN g.geometry_mode='mid_reach' AND o.side IN ('upstream','upstream_pool') THEN 'upstream'
           WHEN g.geometry_mode='mid_reach' AND o.side='downstream' THEN 'downstream'
         END AS effective_side,
         CASE r.rung
           WHEN 'R1' THEN o.wse_sm
           WHEN 'R2' THEN o.wse
           WHEN 'R3' THEN o.wse
           WHEN 'R4' THEN CASE WHEN isfinite(o.wse_sm) AND abs(o.wse_sm)<10000 THEN o.wse_sm ELSE o.wse END
         END AS value_m,
         CASE r.rung
           WHEN 'R1' THEN isfinite(o.wse_sm) AND abs(o.wse_sm)<10000 AND coalesce(o.ice_clim_f,99)<=1 AND coalesce(o.wse_sm_q,99)<=1
           WHEN 'R2' THEN isfinite(o.wse) AND abs(o.wse)<10000 AND coalesce(o.ice_clim_f,99)<=1 AND coalesce(o.node_q,99)<=1
           WHEN 'R3' THEN isfinite(o.wse) AND abs(o.wse)<10000 AND coalesce(o.ice_clim_f,99)<=1 AND coalesce(o.node_q,99)<=1
                AND coalesce(o.dark_frac,99)<=0.5 AND abs(o.xtrk_dist) BETWEEN 10000 AND 60000
                AND coalesce(o.xovr_cal_q,99)<=1 AND coalesce(o.partial_f,99)<=0
           WHEN 'R4' THEN ((isfinite(o.wse_sm) AND abs(o.wse_sm)<10000) OR (isfinite(o.wse) AND abs(o.wse)<10000)) AND coalesce(o.ice_clim_f,99)<=1
         END AS mask_ok
  FROM obs o JOIN geometry g USING(dl_grod_id) CROSS JOIN rungs r
  WHERE o.observation_family IN ('riversp_corridor','riversp_pool')
    AND g.preliminary_branch IN ('riversp_profile','riversp_pool')
    AND (g.geometry_mode='boundary' OR (o.node_id<>g.snapped_node_id AND NOT o.structure_node_location_only))
), retained AS (
  SELECT * EXCLUDE(rn) FROM (
    SELECT *, row_number() OVER(PARTITION BY dl_grod_id,acquisition_granule,rung,effective_side,node_id
                                ORDER BY node_distance_m,reach_id) rn
    FROM expanded WHERE effective_side IS NOT NULL AND mask_ok AND isfinite(value_m)
  ) WHERE rn=1
), sides AS (
  SELECT dl_grod_id, acquisition_granule, rung, tier, effective_side,
         any_value(observation_time_seconds_since_2000) AS observation_time_seconds_since_2000,
         any_value(cycle) AS cycle, any_value(pass) AS pass, any_value(t_start) AS t_start,
         any_value(continent) AS continent,
         count(*) AS retained_node_count,
         count(DISTINCT route_rel_dist_m) AS retained_x_count,
         arg_min(value_m,node_distance_m) AS nearest_wse_m,
         arg_min(node_id,node_distance_m) AS nearest_node_id,
         min(node_distance_m) AS nearest_node_distance_m,
         regr_slope(value_m,route_rel_dist_m) AS ols_slope_m_per_m
  FROM retained GROUP BY 1,2,3,4,5
), paired AS (
  SELECT dl_grod_id, acquisition_granule, rung, tier,
         any_value(observation_time_seconds_since_2000) AS observation_time_seconds_since_2000,
         any_value(cycle) AS cycle, any_value(pass) AS pass, any_value(t_start) AS t_start,
         any_value(continent) AS continent,
         max(retained_node_count) FILTER(WHERE effective_side='upstream') AS upstream_node_count,
         max(retained_node_count) FILTER(WHERE effective_side='downstream') AS downstream_node_count,
         max(nearest_wse_m) FILTER(WHERE effective_side='upstream') AS upstream_wse_m,
         max(nearest_wse_m) FILTER(WHERE effective_side='downstream') AS downstream_wse_m,
         max(nearest_node_id) FILTER(WHERE effective_side='upstream') AS upstream_node_id,
         max(nearest_node_id) FILTER(WHERE effective_side='downstream') AS downstream_node_id,
         max(nearest_node_distance_m) FILTER(WHERE effective_side='upstream') AS upstream_node_distance_m,
         max(nearest_node_distance_m) FILTER(WHERE effective_side='downstream') AS downstream_node_distance_m,
         max(ols_slope_m_per_m) FILTER(WHERE effective_side='upstream') AS upstream_slope_m_per_m,
         max(ols_slope_m_per_m) FILTER(WHERE effective_side='downstream') AS downstream_slope_m_per_m
  FROM sides GROUP BY 1,2,3,4
)
SELECT *, upstream_wse_m-downstream_wse_m AS drop_m,
  CASE
   WHEN coalesce(upstream_node_count,0)<1 THEN 'upstream_insufficient_support'
   WHEN coalesce(downstream_node_count,0)<1 THEN 'downstream_insufficient_support'
   WHEN upstream_slope_m_per_m>0.1 THEN 'upstream_slope_veto'
   WHEN downstream_slope_m_per_m<(-0.1) THEN 'downstream_slope_veto'
   WHEN abs(upstream_wse_m-downstream_wse_m)>1000 THEN 'extreme_drop'
   ELSE 'accepted' END AS pass_status
FROM paired
"""

GEOMETRY_RECOVERY_SQL = r"""
WITH rungs AS (SELECT * FROM (VALUES ('R1'),('R2'),('R3'),('R4')) x(rung)), x AS (
 SELECT o.dl_grod_id,o.riversp_granule acquisition_granule,o.observation_time_seconds_since_2000,o.cycle,o.pass,o.t_start,r.rung,o.node_id,o.reach_id,o.route_rel_dist_m,abs(o.route_rel_dist_m) node_distance_m,
  CASE WHEN o.side IN ('upstream','upstream_pool') THEN 'upstream' WHEN o.side='downstream' THEN 'downstream' END effective_side,
  CASE r.rung WHEN 'R1' THEN o.wse_sm WHEN 'R2' THEN o.wse WHEN 'R3' THEN o.wse WHEN 'R4' THEN CASE WHEN isfinite(o.wse_sm) AND abs(o.wse_sm)<10000 THEN o.wse_sm ELSE o.wse END END value_m,
  CASE r.rung WHEN 'R1' THEN isfinite(o.wse_sm) AND abs(o.wse_sm)<10000 AND coalesce(o.ice_clim_f,99)<=1 AND coalesce(o.wse_sm_q,99)<=1
   WHEN 'R2' THEN isfinite(o.wse) AND abs(o.wse)<10000 AND coalesce(o.ice_clim_f,99)<=1 AND coalesce(o.node_q,99)<=1
   WHEN 'R3' THEN isfinite(o.wse) AND abs(o.wse)<10000 AND coalesce(o.ice_clim_f,99)<=1 AND coalesce(o.node_q,99)<=1 AND coalesce(o.dark_frac,99)<=.5 AND abs(o.xtrk_dist) BETWEEN 10000 AND 60000 AND coalesce(o.xovr_cal_q,99)<=1 AND coalesce(o.partial_f,99)<=0
   WHEN 'R4' THEN ((isfinite(o.wse_sm) AND abs(o.wse_sm)<10000) OR (isfinite(o.wse) AND abs(o.wse)<10000)) AND coalesce(o.ice_clim_f,99)<=1 END mask_ok
 FROM obs o JOIN gf_ids USING(dl_grod_id) JOIN geometry g USING(dl_grod_id) CROSS JOIN rungs r
 WHERE o.observation_family IN ('riversp_corridor','riversp_pool') AND o.node_id<>g.snapped_node_id AND NOT o.structure_node_location_only
), retained AS (SELECT * EXCLUDE(rn) FROM (SELECT *,row_number() OVER(PARTITION BY dl_grod_id,acquisition_granule,rung,effective_side,node_id ORDER BY node_distance_m,reach_id) rn FROM x WHERE effective_side IS NOT NULL AND mask_ok AND isfinite(value_m)) WHERE rn=1),
sides AS (SELECT dl_grod_id,acquisition_granule,rung,effective_side,any_value(observation_time_seconds_since_2000) AS observation_time_seconds_since_2000,any_value(cycle) AS cycle,any_value(pass) AS pass,any_value(t_start) AS t_start,count(*) AS n,arg_min(value_m,node_distance_m) AS wse,arg_min(node_id,node_distance_m) AS node_id,min(node_distance_m) AS dist,regr_slope(value_m,route_rel_dist_m) AS slope FROM retained GROUP BY 1,2,3,4),
paired AS (SELECT dl_grod_id,acquisition_granule,rung,any_value(observation_time_seconds_since_2000) AS observation_time_seconds_since_2000,any_value(cycle) AS cycle,any_value(pass) AS pass,any_value(t_start) AS t_start,max(n) FILTER(WHERE effective_side='upstream') AS upstream_node_count,max(n) FILTER(WHERE effective_side='downstream') AS downstream_node_count,max(wse) FILTER(WHERE effective_side='upstream') AS upstream_wse_m,max(wse) FILTER(WHERE effective_side='downstream') AS downstream_wse_m,max(node_id) FILTER(WHERE effective_side='upstream') AS upstream_node_id,max(node_id) FILTER(WHERE effective_side='downstream') AS downstream_node_id,max(dist) FILTER(WHERE effective_side='upstream') AS upstream_node_distance_m,max(dist) FILTER(WHERE effective_side='downstream') AS downstream_node_distance_m,max(slope) FILTER(WHERE effective_side='upstream') AS upstream_slope_m_per_m,max(slope) FILTER(WHERE effective_side='downstream') AS downstream_slope_m_per_m FROM sides GROUP BY 1,2,3)
SELECT *,upstream_wse_m-downstream_wse_m drop_m,CASE WHEN coalesce(upstream_node_count,0)<1 THEN 'upstream_insufficient_support' WHEN coalesce(downstream_node_count,0)<1 THEN 'downstream_insufficient_support' WHEN upstream_slope_m_per_m>.1 THEN 'upstream_slope_veto' WHEN downstream_slope_m_per_m<-.1 THEN 'downstream_slope_veto' WHEN abs(upstream_wse_m-downstream_wse_m)>1000 THEN 'extreme_drop' ELSE 'accepted' END pass_status FROM paired
"""

HYBRID_GEOMETRY_RECOVERY_SQL = r"""
WITH x AS (
 SELECT o.dl_grod_id,o.riversp_granule acquisition_granule,o.node_id,o.reach_id,o.route_rel_dist_m,abs(o.route_rel_dist_m) dist,o.wse_sm value_m
 FROM obs o JOIN hybrid_meta h USING(dl_grod_id) JOIN geometry g USING(dl_grod_id)
 WHERE o.observation_family IN ('riversp_corridor','riversp_pool') AND o.side='downstream'
  AND o.node_id<>g.snapped_node_id AND NOT o.structure_node_location_only
  AND isfinite(o.wse_sm) AND abs(o.wse_sm)<10000 AND coalesce(o.ice_clim_f,99)<=1 AND coalesce(o.wse_sm_q,99)<=1
), retained AS (SELECT * EXCLUDE(rn) FROM (SELECT *,row_number() OVER(PARTITION BY dl_grod_id,acquisition_granule,node_id ORDER BY dist,reach_id) rn FROM x) WHERE rn=1),
dn AS (SELECT dl_grod_id,acquisition_granule,count(*) downstream_node_count,arg_min(value_m,dist) downstream_wse_m,arg_min(node_id,dist) downstream_node_id,min(dist) downstream_node_distance_m,regr_slope(value_m,route_rel_dist_m) downstream_slope_m_per_m FROM retained GROUP BY 1,2),
h AS (SELECT x.dl_grod_id,x.downstream_riversp_granule AS acquisition_granule,x.cycle_prior AS cycle,x.pass_prior AS pass,x.prior_time_str AS t_start,x.prior_wse AS upstream_wse_m,x.prior_obs_id,x.prior_source_path,m.lake_rung
 FROM hybrid_passes x JOIN hybrid_meta m USING(dl_grod_id)
 WHERE x.level='L2prime' AND x.prior_base_gate_ok AND ((m.lake_rung='H1' AND coalesce(x.half_filter_flag,0)=1) OR (m.lake_rung='H2' AND coalesce(x.prior_ice_clim_f,99)<=1 AND coalesce(x.prior_quality_f,99)<=1))
 QUALIFY row_number() OVER(PARTITION BY x.dl_grod_id,x.downstream_riversp_granule ORDER BY x.prior_source_path,x.prior_obs_id)=1)
SELECT h.dl_grod_id,h.acquisition_granule,'R1' rung,h.cycle,h.pass,h.t_start,d.downstream_node_count,h.upstream_wse_m,d.downstream_wse_m,NULL::BIGINT upstream_node_id,d.downstream_node_id,NULL::DOUBLE upstream_node_distance_m,d.downstream_node_distance_m,NULL::DOUBLE upstream_slope_m_per_m,d.downstream_slope_m_per_m,h.prior_obs_id,h.prior_source_path,h.lake_rung,h.upstream_wse_m-d.downstream_wse_m drop_m,
 CASE WHEN coalesce(d.downstream_node_count,0)<1 THEN 'downstream_insufficient_support' WHEN d.downstream_slope_m_per_m<-.1 THEN 'downstream_slope_veto' WHEN abs(h.upstream_wse_m-d.downstream_wse_m)>1000 THEN 'extreme_drop' ELSE 'accepted' END pass_status
FROM h LEFT JOIN dn d USING(dl_grod_id,acquisition_granule)
"""

RIVER_UP_OBS_DOWN_SQL = r"""
WITH rungs AS (SELECT * FROM (VALUES ('R1'),('R2'),('R3'),('R4')) x(rung)), x AS (
 SELECT o.dl_grod_id,o.riversp_granule,o.cycle,o.pass,o.t_start,r.rung,o.node_id,o.reach_id,o.route_rel_dist_m,abs(o.route_rel_dist_m) dist,
  CASE r.rung WHEN 'R1' THEN o.wse_sm WHEN 'R2' THEN o.wse WHEN 'R3' THEN o.wse WHEN 'R4' THEN CASE WHEN isfinite(o.wse_sm) AND abs(o.wse_sm)<10000 THEN o.wse_sm ELSE o.wse END END value_m,
  CASE r.rung WHEN 'R1' THEN isfinite(o.wse_sm) AND abs(o.wse_sm)<10000 AND coalesce(o.ice_clim_f,99)<=1 AND coalesce(o.wse_sm_q,99)<=1 WHEN 'R2' THEN isfinite(o.wse) AND abs(o.wse)<10000 AND coalesce(o.ice_clim_f,99)<=1 AND coalesce(o.node_q,99)<=1 WHEN 'R3' THEN isfinite(o.wse) AND abs(o.wse)<10000 AND coalesce(o.ice_clim_f,99)<=1 AND coalesce(o.node_q,99)<=1 AND coalesce(o.dark_frac,99)<=.5 AND abs(o.xtrk_dist) BETWEEN 10000 AND 60000 AND coalesce(o.xovr_cal_q,99)<=1 AND coalesce(o.partial_f,99)<=0 WHEN 'R4' THEN ((isfinite(o.wse_sm) AND abs(o.wse_sm)<10000) OR (isfinite(o.wse) AND abs(o.wse)<10000)) AND coalesce(o.ice_clim_f,99)<=1 END mask_ok
 FROM obs o JOIN row7_ids USING(dl_grod_id) JOIN geometry g USING(dl_grod_id) CROSS JOIN rungs r
 WHERE o.observation_family IN ('riversp_corridor','riversp_pool') AND o.side IN ('upstream','upstream_pool') AND (g.geometry_mode='boundary' OR (o.node_id<>g.snapped_node_id AND NOT o.structure_node_location_only))
), retained AS (SELECT * EXCLUDE(rn) FROM (SELECT *,row_number() OVER(PARTITION BY dl_grod_id,riversp_granule,rung,node_id ORDER BY dist,reach_id) rn FROM x WHERE mask_ok AND isfinite(value_m)) WHERE rn=1),
up AS (SELECT dl_grod_id,cycle,pass,rung,any_value(riversp_granule) riversp_granule,any_value(t_start) river_t_start,count(*) upstream_node_count,arg_min(value_m,dist) upstream_wse_m,arg_min(node_id,dist) upstream_node_id,min(dist) upstream_node_distance_m,regr_slope(value_m,route_rel_dist_m) upstream_slope_m_per_m FROM retained GROUP BY 1,2,3,4)
SELECT u.*,l.source_path,l.obs_id,l.lake_downstream_wse_m,l.lake_downstream_distance_m,l.lake_t_start,u.upstream_wse_m-l.lake_downstream_wse_m drop_m,
 CASE WHEN u.upstream_node_count<1 THEN 'upstream_insufficient_support' WHEN u.upstream_slope_m_per_m>.1 THEN 'upstream_slope_veto' WHEN abs(u.upstream_wse_m-l.lake_downstream_wse_m)>1000 THEN 'extreme_drop' ELSE 'accepted' END pass_status
FROM up u JOIN lake_down l USING(dl_grod_id,cycle,pass)
"""

PRIOR_QUALITY_RECOVERY_SQL = r"""
WITH h1c AS (SELECT dl_grod_id,count(*) FILTER(WHERE half_mad_accepted) n
  FROM h1_passes GROUP BY 1),
a AS (
 SELECT h.dl_grod_id,h.prior_granule AS acquisition_granule,h.prior_time AS observation_time_seconds_since_2000,
        h.drop_m,median(h.drop_m) OVER(PARTITION BY h.dl_grod_id) center,
        count(*) OVER(PARTITION BY h.dl_grod_id) n
 FROM hybrid_passes h
 LEFT JOIN h1c USING(dl_grod_id)
 WHERE h.level='L2prime' AND coalesce(h1c.n,0)<3 AND h.prior_base_gate_ok
   AND h.fit_status='accepted' AND h.pass_status='accepted' AND isfinite(h.drop_m) AND abs(h.drop_m)<=1000
   AND coalesce(h.prior_ice_clim_f,99)<=1 AND coalesce(h.prior_quality_f,99)<=1
), b AS (SELECT *,median(abs(drop_m-center)) OVER(PARTITION BY dl_grod_id) mad FROM a)
SELECT *,CASE WHEN n<5 OR mad=0 OR abs(drop_m-center)<=3*1.4826*mad THEN false ELSE true END mad_rejected FROM b
"""

def query_frames(sql, **frames):
    """Evaluate a source SQL expression on caller-supplied pandas relations."""
    with duckdb.connect() as connection:
        for name, frame in frames.items():
            connection.register(name, frame)
        return connection.execute(sql).fetchdf()


def river_passes(observations, geometry):
    """Return all four RiverSP mask results before symmetric slope/MAD screening."""
    with duckdb.connect() as connection:
        connection.register('obs', observations)
        connection.register('geometry', geometry)
        connection.execute('CREATE TEMP TABLE rungs AS '+RIVER_RUNGS_SQL)
        return connection.execute(RIVER_PASSES_SQL).fetchdf()
