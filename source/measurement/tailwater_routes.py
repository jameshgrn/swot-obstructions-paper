"""Mapped downstream support beyond the immediate RiverSP corridor."""
from __future__ import annotations

import duckdb
import pandas as pd


def long_tailwater_support(associations, sword_db, limit_m=32_890.06432765915, max_depth=96):
    """Traverse the mapped downstream main route without choosing by head."""
    base = associations.loc[
        associations.snap_distance_m.le(1000.0),
        [
            "target_row_id", "dl_grod_id", "snap_band", "preliminary_branch",
            "lake_context_route", "snapped_node_id", "snapped_reach_id",
            "snap_distance_m", "region", "junction_adjacent",
            "snapped_node_dist_out", "snapped_node_hydro_dist_out",
        ],
    ].copy()
    base["current_reach_id"] = base.snapped_reach_id.astype("int64")
    base["route_depth"] = 0
    frontier = base[["target_row_id", "current_reach_id", "route_depth"]].copy()
    pairs = [frontier.copy()]
    seen = set(zip(frontier.target_row_id.astype(int), frontier.current_reach_id.astype(int)))

    con = duckdb.connect(str(sword_db), read_only=True)
    con.register("route_base", base[["target_row_id", "snapped_node_dist_out"]])
    for depth in range(1, max_depth + 1):
        con.register("frontier", frontier)
        nxt = con.execute(
            """
            select f.target_row_id,try_cast(r.rch_id_dn_main as bigint) as current_reach_id,
                   ?::integer as route_depth
            from frontier f
            join route_base b using(target_row_id)
            join reaches r on r.reach_id=f.current_reach_id
            left join nodes n on n.reach_id=try_cast(r.rch_id_dn_main as bigint)
            where try_cast(r.rch_id_dn_main as bigint) is not null
              and try_cast(r.rch_id_dn_main as bigint)>0
              and try_cast(r.rch_id_dn_main as bigint)<>f.current_reach_id
            group by f.target_row_id,r.rch_id_dn_main,b.snapped_node_dist_out
            having max(n.dist_out) is null or b.snapped_node_dist_out-max(n.dist_out)<=?
            """,
            [depth, limit_m],
        ).df()
        con.unregister("frontier")
        if nxt.empty:
            break
        keep = []
        for row in nxt.itertuples(index=False):
            key = (int(row.target_row_id), int(row.current_reach_id))
            if key not in seen:
                seen.add(key)
                keep.append(True)
            else:
                keep.append(False)
        frontier = nxt.loc[keep].copy()
        if frontier.empty:
            break
        pairs.append(frontier)
    else:
        raise RuntimeError(f"Downstream traversal reached max_depth={max_depth}; contract route may be truncated")

    target_reaches = pd.concat(pairs, ignore_index=True)
    target_reaches = target_reaches.merge(base.drop(columns=["current_reach_id", "route_depth"]), on="target_row_id")
    con.unregister("route_base")
    con.register("target_reaches", target_reaches)
    support = con.execute(
        """
        select t.target_row_id,t.dl_grod_id,t.snap_band,t.preliminary_branch,t.lake_context_route,
               t.snapped_node_id,t.snapped_reach_id,t.snap_distance_m,t.region,t.junction_adjacent,
               t.snapped_node_dist_out as obstruction_route_dist_out,
               t.snapped_node_hydro_dist_out as obstruction_hydro_dist_out,
               cast(null as bigint) as rch_id_up_main,
               cast(null as bigint) as rch_id_dn_main,
               t.current_reach_id as selected_main_neighbor_reach_id,
               n.node_id as channel_node_id,n.reach_id as channel_node_reach_id,
               n.lakeflag as channel_node_lakeflag,n.x as channel_node_lon,n.y as channel_node_lat,
               n.dist_out-t.snapped_node_dist_out as route_rel_dist_m,
               abs(n.dist_out-t.snapped_node_dist_out) as abs_route_rel_dist_m,
               n.hydro_dist_out-t.snapped_node_hydro_dist_out as hydro_rel_dist_m,
               'routed_long_tailwater_search' as support_role,'downstream' as side,
               t.route_depth
        from target_reaches t join nodes n on n.reach_id=t.current_reach_id
        where n.lakeflag=0
          and n.dist_out<=t.snapped_node_dist_out
          and t.snapped_node_dist_out-n.dist_out>2500.0
          and t.snapped_node_dist_out-n.dist_out<=?
        qualify row_number() over(
          partition by t.target_row_id,n.node_id
          order by t.route_depth,t.current_reach_id
        )=1
        order by t.target_row_id,abs_route_rel_dist_m,n.node_id
        """,
        [limit_m],
    ).df()
    con.close()
    return support
