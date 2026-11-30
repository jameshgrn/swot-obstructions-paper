"""Same-acquisition LakeSP Observed pairing with verified upstream/downstream sides."""
from __future__ import annotations

import numpy as np
import pandas as pd


def build_pairs(obs: pd.DataFrame, eligible_ids: set[int], diagnostic_ids: set[int]) -> pd.DataFrame:
    wse = pd.to_numeric(obs.wse, errors="coerce")
    valid = (
        pd.to_numeric(obs.quality_f, errors="coerce").le(1)
        & pd.to_numeric(obs.ice_clim_f, errors="coerce").le(1)
        & wse.notna() & wse.abs().lt(10_000)
    )


    upstream = obs.boundary_upstream_projection_m.gt(0)
    corridor_downstream = obs.corridor_side_500m.eq("downstream")



    disagreement_abstention = upstream & corridor_downstream
    downstream = corridor_downstream & ~upstream
    selected = obs.loc[
        obs.dl_grod_id.astype(int).isin(eligible_ids | diagnostic_ids) & valid & (upstream | downstream)
    ].copy()
    selected["obs_obs_side"] = np.where(upstream.loc[selected.index], "upstream", "downstream")
    selected = selected.sort_values(
        ["dl_grod_id", "source_path", "obs_obs_side", "distance_m", "obs_id", "_repeat_ordinal"],
        kind="mergesort",
    ).drop_duplicates(["dl_grod_id", "source_path", "obs_obs_side"], keep="first")
    columns = ["dl_grod_id", "source_path", "obs_id", "wse", "distance_m", "t_start", "t_end", "cycle", "pass", "quality_f", "ice_clim_f"]
    up = selected.loc[selected.obs_obs_side.eq("upstream"), columns].rename(columns={c: f"upstream_{c}" for c in columns if c not in ["dl_grod_id", "source_path"]})
    down = selected.loc[selected.obs_obs_side.eq("downstream"), columns].rename(columns={c: f"downstream_{c}" for c in columns if c not in ["dl_grod_id", "source_path"]})
    pairs = up.merge(down, on=["dl_grod_id", "source_path"], how="inner", validate="one_to_one")
    if not pairs.upstream_cycle.eq(pairs.downstream_cycle).all() or not pairs.upstream_pass.eq(pairs.downstream_pass).all():
        raise SystemExit("STOP: same-file Obs pair did not retain identical cycle/pass")
    pairs["drop_m"] = pd.to_numeric(pairs.upstream_wse) - pd.to_numeric(pairs.downstream_wse)
    pairs["valid_head"] = pairs.drop_m.notna() & pairs.drop_m.abs().le(1000)
    pairs["mad_rejected"] = False
    pairs["mad_center_m"] = np.nan
    pairs["mad_m"] = np.nan
    for did, index in pairs.loc[pairs.valid_head].groupby("dl_grod_id").groups.items():
        values = pairs.loc[index, "drop_m"].to_numpy(float)
        center = float(np.median(values))
        mad = float(np.median(np.abs(values - center)))
        reject = np.zeros(len(values), dtype=bool) if len(values) < 5 or mad == 0 else np.abs(values - center) > 3 * 1.4826 * mad
        pairs.loc[index, "mad_center_m"] = center
        pairs.loc[index, "mad_m"] = mad
        pairs.loc[index, "mad_rejected"] = reject
    pairs["retained"] = pairs.valid_head & ~pairs.mad_rejected
    pairs["pairing_family"] = "lakesp_obs_obs"
    pairs["estimator_family"] = "lakesp_obs_obs"
    pairs["pairing_family_precedence"] = "lowest_fill_only"
    pairs["filter"] = "H2_ice_clim_f_le1_quality_f_le1_MAD_k3"
    pairs.attrs["projection_upstream_corridor_downstream_disagreement_abstention_rows"] = int(
        (disagreement_abstention & obs.dl_grod_id.astype(int).isin(eligible_ids | diagnostic_ids)).sum()
    )
    return pairs.sort_values(["dl_grod_id", "upstream_t_start", "source_path"])
