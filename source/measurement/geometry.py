"""Inventory snapping, river-route support and obstruction geometry."""
from __future__ import annotations

import math
from pathlib import Path
import duckdb
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from shapely import from_wkb
from shapely.ops import transform

EARTH_RADIUS_M = 6_371_000.0


def unit_xyz(lon_deg: np.ndarray, lat_deg: np.ndarray) -> np.ndarray:
    lon = np.deg2rad(lon_deg)
    lat = np.deg2rad(lat_deg)
    return np.c_[np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]

def snap_all(universe: pd.DataFrame, sword_db: Path) -> pd.DataFrame:
    query_xyz = unit_xyz(universe.dl_grod_lon.to_numpy(float), universe.dl_grod_lat.to_numpy(float))
    best_m = np.full(len(universe), np.inf)
    best_node = np.full(len(universe), -1, dtype=np.int64)
    best_reach = np.full(len(universe), -1, dtype=np.int64)
    best_region = np.full(len(universe), "", dtype=object)
    con = duckdb.connect(str(sword_db), read_only=True)
    regions = [x[0] for x in con.execute("select distinct region from nodes order by region").fetchall()]
    for region in regions:
        nodes = con.execute(
            "select node_id,reach_id,x,y from nodes where region=? and x is not null and y is not null",
            [region],
        ).df()
        xyz = unit_xyz(nodes.x.to_numpy(float), nodes.y.to_numpy(float))
        chord, index = cKDTree(xyz).query(query_xyz, k=1)
        distance_m = EARTH_RADIUS_M * 2.0 * np.arcsin(np.minimum(1.0, chord / 2.0))
        take = distance_m < best_m
        best_m[take] = distance_m[take]
        selected = index[take]
        best_node[take] = nodes.node_id.to_numpy(np.int64)[selected]
        best_reach[take] = nodes.reach_id.to_numpy(np.int64)[selected]
        best_region[take] = region
    con.close()
    out = universe.copy()
    out["snapped_node_id"] = best_node
    out["snapped_reach_id"] = best_reach
    out["snap_distance_m"] = best_m
    out["region"] = best_region
    out["snap_band"] = np.select(
        [out.snap_distance_m.le(500.0), out.snap_distance_m.le(1000.0)],
        ["primary_le_500m", "recovery_500_1000m"],
        default="outside_1000m",
    )
    return out

def enrich_associations(snapped: pd.DataFrame, sword_db: Path) -> pd.DataFrame:
    con = duckdb.connect(str(sword_db), read_only=True)
    con.register("snapped", snapped)
    out = con.execute(
        """
        select row_number() over(order by s.dl_grod_id)::bigint as target_row_id,
               s.*,n.x as snapped_node_lon,n.y as snapped_node_lat,
               n.dist_out as snapped_node_dist_out,n.hydro_dist_out as snapped_node_hydro_dist_out,
               n.lakeflag as structure_node_lakeflag,n.obstr_type as structure_node_obstr_type,
               r.lakeflag as snapped_reach_lakeflag,r.n_rch_up,r.n_rch_down,
               r.rch_id_up_main,r.rch_id_dn_main,r.main_side,r.is_mainstem,r.main_path_id,
               u.lakeflag as upstream_main_reach_lakeflag,
               d.lakeflag as downstream_main_reach_lakeflag,
               (coalesce(r.n_rch_up,0)>1 or coalesce(r.n_rch_down,0)>1) as junction_adjacent
        from snapped s
        join nodes n on n.node_id=s.snapped_node_id
        join reaches r on r.reach_id=s.snapped_reach_id
        left join reaches u on u.reach_id=r.rch_id_up_main
        left join reaches d on d.reach_id=r.rch_id_dn_main
        order by s.dl_grod_id
        """
    ).df()
    con.close()
    out["lake_context_route"] = out.structure_node_lakeflag.fillna(0).ne(0) | out.snapped_reach_lakeflag.fillna(0).ne(0)
    out["preliminary_branch"] = np.where(out.lake_context_route, "hybrid", "riversp_profile")
    out["pool_reach_id"] = np.nan
    out["pool_reach_orientation"] = pd.NA
    return out

def apply_frozen_pool_identity_current_geometry(
    associations: pd.DataFrame, pool_targets_path: Path
) -> pd.DataFrame:
    'Validate fixed river-pool identities against the supplied SWORD topology.'
    pool = pd.read_csv(pool_targets_path, usecols=["dl_grod_id", "lake_reach_id"])
    pool = pool.drop_duplicates("dl_grod_id")
    if len(pool) != 317:
        raise RuntimeError("The river-pool table must contain 317 unique DL-GROD IDs")
    out = associations.merge(pool, on="dl_grod_id", how="left", suffixes=("", "_frozen"))
    pool_candidate = out.lake_reach_id.notna()
    current_adjacent = (
        out.lake_reach_id.eq(out.snapped_reach_id)
        | out.lake_reach_id.eq(out.rch_id_up_main)
        | out.lake_reach_id.eq(out.rch_id_dn_main)
    )
    if not current_adjacent[pool_candidate].all():
        raise RuntimeError("A pool reach is outside the snapped reach and its main upstream and downstream neighbors in SWORD v17c")
    selected_pool = pool_candidate & ~out.lake_context_route
    out.loc[selected_pool, "preliminary_branch"] = "riversp_pool"
    out.loc[selected_pool, "pool_reach_id"] = out.loc[selected_pool, "lake_reach_id"]
    out.loc[selected_pool, "pool_reach_orientation"] = np.select(
        [
            out.loc[selected_pool, "lake_reach_id"].eq(out.loc[selected_pool, "snapped_reach_id"]),
            out.loc[selected_pool, "lake_reach_id"].eq(out.loc[selected_pool, "rch_id_up_main"]),
        ],
        ["snapped", "upstream_main"],
        default="downstream_main",
    )
    return out.drop(columns="lake_reach_id")

def pool_support(con: duckdb.DuckDBPyConnection, associations: pd.DataFrame) -> pd.DataFrame:
    con.register("pool_associations", associations)
    return con.execute(
        """
        select a.target_row_id,a.dl_grod_id,a.snap_band,a.preliminary_branch,a.lake_context_route,
               a.snapped_node_id,a.snapped_reach_id,a.snap_distance_m,a.region,a.junction_adjacent,
               a.pool_reach_id,a.pool_reach_orientation,
               n.node_id as channel_node_id,n.reach_id as channel_node_reach_id,
               n.lakeflag as channel_node_lakeflag,n.x as channel_node_lon,n.y as channel_node_lat,
               n.dist_out-a.snapped_node_dist_out as route_rel_dist_m,
               abs(n.dist_out-a.snapped_node_dist_out) as abs_route_rel_dist_m,
               n.hydro_dist_out-a.snapped_node_hydro_dist_out as hydro_rel_dist_m,
               'fixed_riversp_pool_reach' as support_role,'upstream_pool' as side
        from pool_associations a join nodes n on n.reach_id=try_cast(a.pool_reach_id as bigint)
        where a.preliminary_branch='riversp_pool' and a.snap_distance_m<=1000
          and abs(n.dist_out-a.snapped_node_dist_out)<=15000
        order by a.target_row_id,abs_route_rel_dist_m,n.node_id
        """
    ).df()

def routed_side(con: duckdb.DuckDBPyConnection, associations: pd.DataFrame, side: str) -> pd.DataFrame:
    if side not in {"upstream", "downstream"}:
        raise ValueError(side)
    main_field = "rch_id_up_main" if side == "upstream" else "rch_id_dn_main"
    sign = ">=" if side == "upstream" else "<="
    same_role = f"snapped_reach_strict_{side}"
    neighbor_role = f"immediate_{side}_main_reach"
    con.register("associations", associations)
    return con.execute(
        f"""
        with base as (
          select a.*,sn.dist_out as obstruction_route_dist_out,
                 sn.hydro_dist_out as obstruction_hydro_dist_out,
                 r.{main_field} as selected_main_neighbor_reach_id
          from associations a
          join nodes sn on sn.node_id=a.snapped_node_id
          join reaches r on r.reach_id=a.snapped_reach_id
          where a.snap_distance_m<=1000.0
        ), candidates as (
          select b.*,n.node_id as channel_node_id,n.reach_id as channel_node_reach_id,
                 n.lakeflag as channel_node_lakeflag,n.x as channel_node_lon,n.y as channel_node_lat,
                 n.dist_out-b.obstruction_route_dist_out as route_rel_dist_m,
                 n.hydro_dist_out-b.obstruction_hydro_dist_out as hydro_rel_dist_m,
                 '{same_role}' as support_role,'{side}' as side
          from base b join nodes n on n.reach_id=b.snapped_reach_id
          where n.lakeflag=0 and n.dist_out {sign} b.obstruction_route_dist_out
            and abs(n.dist_out-b.obstruction_route_dist_out)<=2500.0
          union all
          select b.*,n.node_id,n.reach_id,n.lakeflag,n.x,n.y,
                 n.dist_out-b.obstruction_route_dist_out,
                 n.hydro_dist_out-b.obstruction_hydro_dist_out,
                 '{neighbor_role}','{side}'
          from base b join nodes n on n.reach_id=b.selected_main_neighbor_reach_id
          where n.lakeflag=0 and n.dist_out {sign} b.obstruction_route_dist_out
            and abs(n.dist_out-b.obstruction_route_dist_out)<=2500.0
        )
        select target_row_id,dl_grod_id,snap_band,preliminary_branch,lake_context_route,
               snapped_node_id,snapped_reach_id,snap_distance_m,region,junction_adjacent,
               obstruction_route_dist_out,obstruction_hydro_dist_out,
               rch_id_up_main,rch_id_dn_main,selected_main_neighbor_reach_id,
               channel_node_id,channel_node_reach_id,channel_node_lakeflag,
               channel_node_lon,channel_node_lat,route_rel_dist_m,abs(route_rel_dist_m) as abs_route_rel_dist_m,
               hydro_rel_dist_m,support_role,side
        from candidates
        qualify row_number() over(partition by target_row_id,channel_node_id order by support_role)=1
        order by target_row_id,abs_route_rel_dist_m,channel_node_id
        """
    ).df()

def haversine(lon1, lat1, lon2, lat2):
    lon1, lat1, lon2, lat2 = map(np.radians, [lon1, lat1, lon2, lat2])
    dlon, dlat = lon2 - lon1, lat2 - lat1
    a = np.sin(dlat / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon / 2) ** 2
    return 6_371_008.8 * 2 * np.arcsin(np.sqrt(a))

def build_geometry(
    terminal: pd.DataFrame, sword: Path, probe_geometry: Path, out: Path
) -> pd.DataFrame:
    ids = terminal[["snapped_reach_id"]].dropna().astype("int64").drop_duplicates()
    con = duckdb.connect(str(sword), read_only=True)
    con.register("wanted", ids)
    topo = con.execute(
        """
        SELECT r.reach_id AS snapped_reach_id, r.up_node_id, r.dn_node_id, r.rch_id_up_main, r.rch_id_dn_main,
               r.grod_id AS reach_grod_id, r.facc,
               nu.x AS up_lon, nu.y AS up_lat, nd.x AS dn_lon, nd.y AS dn_lat,
               nu.grod_id AS up_grod_id, nd.grod_id AS dn_grod_id,
               nu.obstr_type AS up_obstr_type, nd.obstr_type AS dn_obstr_type,
               st_aswkb(g.geom) AS geom_wkb
        FROM reaches r JOIN wanted w ON r.reach_id=w.snapped_reach_id
        LEFT JOIN nodes nu ON nu.node_id=r.up_node_id AND nu.region=r.region
        LEFT JOIN nodes nd ON nd.node_id=r.dn_node_id AND nd.region=r.region
        LEFT JOIN reach_geometries g ON g.reach_id=r.reach_id
        """
    ).fetchdf()
    con.close()
    keep = ["dl_grod_id", "dl_grod_lon", "dl_grod_lat", "snapped_node_id", "snapped_reach_id",
            "snap_distance_m", "preliminary_branch", "type", "region", "rch_id_up_main", "rch_id_dn_main"]
    g = terminal[keep].copy().merge(topo, on="snapped_reach_id", how="left", suffixes=("_ledger", "_sword"))
    for col in ["dl_grod_lon", "dl_grod_lat", "up_lon", "up_lat", "dn_lon", "dn_lat"]:
        g[col] = pd.to_numeric(g[col], errors="coerce")
    g["distance_to_up_break_m"] = haversine(g.dl_grod_lon, g.dl_grod_lat, g.up_lon, g.up_lat)
    g["distance_to_dn_break_m"] = haversine(g.dl_grod_lon, g.dl_grod_lat, g.dn_lon, g.dn_lat)
    g["nearest_break_distance_m"] = g[["distance_to_up_break_m", "distance_to_dn_break_m"]].min(axis=1)
    g["nearest_break_endpoint"] = np.where(
        g.distance_to_up_break_m <= g.distance_to_dn_break_m, "upstream", "downstream"
    )
    up_obstruction = (
        pd.to_numeric(g.up_grod_id, errors="coerce").fillna(0).gt(0)
        | pd.to_numeric(g.up_obstr_type, errors="coerce").fillna(0).gt(0)
    )
    dn_obstruction = (
        pd.to_numeric(g.dn_grod_id, errors="coerce").fillna(0).gt(0)
        | pd.to_numeric(g.dn_obstr_type, errors="coerce").fillna(0).gt(0)
    )
    g["distance_to_up_obstruction_break_m"] = g.distance_to_up_break_m.where(up_obstruction)
    g["distance_to_dn_obstruction_break_m"] = g.distance_to_dn_break_m.where(dn_obstruction)
    g["nearest_obstruction_break_distance_m"] = g[
        ["distance_to_up_obstruction_break_m", "distance_to_dn_obstruction_break_m"]
    ].min(axis=1)
    g["obstruction_break_endpoint"] = np.select(
        [
            g.distance_to_up_obstruction_break_m.notna()
            & (
                g.distance_to_dn_obstruction_break_m.isna()
                | g.distance_to_up_obstruction_break_m.le(g.distance_to_dn_obstruction_break_m)
            ),
            g.distance_to_dn_obstruction_break_m.notna(),
        ],
        ["upstream", "downstream"],
        default="",
    )
    neighbor = np.where(g.obstruction_break_endpoint.eq("upstream"), g.rch_id_up_main_sword, g.rch_id_dn_main_sword)
    g["boundary_neighbor_reach_id"] = pd.to_numeric(neighbor, errors="coerce")
    for tol in [100, 150, 200]:
        g[f"geometry_mode_t{tol}"] = np.where(
            g.nearest_obstruction_break_distance_m.le(tol)
            & g.boundary_neighbor_reach_id.notna()
            & g.boundary_neighbor_reach_id.ne(0),
            "boundary", "mid_reach"
        )
    g["geometry_mode"] = g.geometry_mode_t150
    g["grod_provenance"] = np.where(
        pd.to_numeric(g.reach_grod_id, errors="coerce").fillna(0).gt(0) | up_obstruction | dn_obstruction,
        "SWORD_GROD_linked", "DL_only_or_unmatched"
    )
    distances = []
    for row in g[["dl_grod_lon", "dl_grod_lat", "geom_wkb"]].itertuples(index=False):
        if row.geom_wkb is None or not np.isfinite(row.dl_grod_lon) or not np.isfinite(row.dl_grod_lat):
            distances.append(np.nan)
            continue
        try:
            line = from_wkb(bytes(row.geom_wkb))
            lon0, lat0 = float(row.dl_grod_lon), float(row.dl_grod_lat)
            coslat = math.cos(math.radians(lat0))
            metric = transform(lambda x, y, z=None: ((np.asarray(x)-lon0)*111_320*coslat, (np.asarray(y)-lat0)*110_574), line)
            distances.append(float(metric.distance(__import__("shapely").Point(0, 0))))
        except Exception:
            distances.append(np.nan)
    g["orthogonal_snap_distance_m"] = distances
    finite = g.orthogonal_snap_distance_m.dropna()
    p99 = float(finite.quantile(0.99)) if len(finite) else np.nan
    g["orthogonal_snap_tail_flag"] = g.orthogonal_snap_distance_m.gt(p99)
    g["orthogonal_snap_tail_threshold_p99_m"] = p99
    probe = duckdb.connect().execute(
        """SELECT dl_grod_id, count(*) AS probe_a_obs_geometry_rows,
                  count(DISTINCT obs_id) AS probe_a_obs_features
             FROM read_parquet(?) GROUP BY 1""",
        [str(probe_geometry)],
    ).fetchdf()



    g = g.merge(probe, on="dl_grod_id", how="left", validate="one_to_one")
    g["probe_a_obs_geometry_rows"] = g.probe_a_obs_geometry_rows.fillna(0).astype("int64")
    g["probe_a_obs_features"] = g.probe_a_obs_features.fillna(0).astype("int64")
    g.drop(columns=["geom_wkb"]).to_csv(out, index=False)
    return g.drop(columns=["geom_wkb"])
