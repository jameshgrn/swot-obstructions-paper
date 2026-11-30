"""Fixed-Prior downstream fitted-support and horizontal-elevation primitives."""
from __future__ import annotations

import numpy as np
import pandas as pd
from numpy.polynomial import polynomial as poly
from scipy.interpolate import interp1d
from statsmodels.nonparametric.smoothers_lowess import lowess

LEVELS = ("L0", "L1", "L2", "L2prime", "L3")
GROUP = ["target_row_id", "dl_grod_id", "riversp_source_path", "riversp_granule", "cycle", "pass", "continent", "t_start", "t_end", "side"]


def fit_lowess_and_evaluate(x: np.ndarray, y: np.ndarray, eval_x: float) -> tuple[float, float, str]:
    if len(x) < 3:
        coef = poly.polyfit(x, y, deg=1)
        return float(poly.polyval(eval_x, coef)), float(coef[1]), "linear_two_node"
    method = "lowess_frac0p5_it3"
    try:
        result = lowess(y[np.argsort(x)], np.sort(x), frac=0.5, it=3, delta=0.0, return_sorted=True)
        xx, yy = result[:, 0], result[:, 1]
        if len(np.unique(xx)) < 2:
            raise ValueError("lowess_unique_x_lt_2")
        if eval_x < xx.min():
            slope = (yy[1] - yy[0]) / (xx[1] - xx[0])
            fitted = yy[0] + slope * (eval_x - xx[0])
        elif eval_x > xx.max():
            slope = (yy[-1] - yy[-2]) / (xx[-1] - xx[-2])
            fitted = yy[-1] + slope * (eval_x - xx[-1])
        else:
            fitted = float(interp1d(xx, yy, kind="linear")(eval_x))
            index = np.searchsorted(xx, eval_x)
            index = min(max(index, 1), len(xx) - 1)
            slope = (yy[index] - yy[index - 1]) / (xx[index] - xx[index - 1])
        return float(fitted), float(slope), method
    except Exception:
        coef = poly.polyfit(x, y, deg=1)
        return float(poly.polyval(eval_x, coef)), float(coef[1]), "linear_fit_fallback"

def null_or_le(series: pd.Series, value: float) -> pd.Series:
    numeric = pd.to_numeric(series, errors="coerce")
    return numeric.isna() | numeric.le(value)

def unsigned_lt(series: pd.Series, value: int, null_pass: bool = True) -> pd.Series:
    numeric = pd.to_numeric(series, errors="coerce")
    return (numeric.isna() if null_pass else False) | numeric.lt(value)

def level_mask(frame: pd.DataFrame, level: str) -> pd.Series:



    distance = pd.to_numeric(frame.abs_route_rel_dist_m, errors="coerce")
    valid = frame.hard_valid_wse.astype(bool) & distance.gt(1e-6)
    if level == "L0":
        return valid
    ice = null_or_le(frame.ice_clim_f, 1)
    if level == "L1":
        return valid & ice
    smooth = frame.value_source.eq("wse_sm")
    if level == "L2":
        quality = np.where(
            smooth,
            null_or_le(frame.wse_sm_q, 2) & unsigned_lt(frame.wse_sm_q_b, 4_194_304),
            unsigned_lt(frame.node_q_b, 4_194_304),
        )
        return valid & ice & quality
    if level == "L2prime":
        quality = np.where(
            smooth,
            null_or_le(frame.wse_sm_q, 1) & unsigned_lt(frame.wse_sm_q_b, 262_144),
            unsigned_lt(frame.node_q_b, 262_144),
        )
        return valid & ice & quality
    if level != "L3":
        raise ValueError(level)
    bits = pd.Series(
        pd.to_numeric(np.where(smooth, frame.wse_sm_q_b, frame.node_q_b), errors="coerce"),
        index=frame.index,
    )
    bit_ok = bits.isna() | ((bits.fillna(0).astype("uint64") & np.uint64(8_945_156)) == 0)
    xtrk = pd.to_numeric(frame.xtrk_dist, errors="coerce")
    raw = pd.to_numeric(frame.wse, errors="coerce")
    prior = pd.to_numeric(frame.p_wse, errors="coerce")
    prior_ok = prior.isna() | (raw.sub(prior).abs() < 10)
    return (
        valid & ice & bit_ok & null_or_le(frame.node_q, 1) & null_or_le(frame.xovr_cal_q, 1)
        & null_or_le(frame.dark_frac, 0.5)
        & (xtrk.isna() | xtrk.abs().between(10_000, 60_000, inclusive="both"))
        & null_or_le(frame.partial_f, 0) & prior_ok
    )

def fit_side(group: pd.DataFrame, level: str) -> dict[str, object]:
    row = {name: group.iloc[0][name] for name in GROUP}
    row["level"] = level
    row["candidate_node_rows"] = int(len(group))
    row["structure_location_rows_excluded"] = int(
        pd.to_numeric(group.abs_route_rel_dist_m, errors="coerce").le(1e-6).sum()
    )
    retained = group.loc[level_mask(group, level)].sort_values(["abs_route_rel_dist_m", "node_id"])
    retained = retained.drop_duplicates("node_id", keep="first")
    row["retained_node_count"] = int(len(retained))
    row["excluded_node_count"] = int(group.node_id.nunique() - retained.node_id.nunique())
    if len(retained) < 2:
        row.update(fit_status="insufficient_support", fit_rejection_reason="fewer_than_two_nodes_after_level_mask")
        return row
    x = pd.to_numeric(retained.route_rel_dist_m, errors="coerce").to_numpy(float)
    y = pd.to_numeric(retained.selected_wse_m, errors="coerce").to_numpy(float)
    finite = np.isfinite(x) & np.isfinite(y)
    x, y = x[finite], y[finite]
    if len(x) < 2:
        row.update(fit_status="insufficient_support", fit_rejection_reason="fewer_than_two_finite_distance_wse_pairs")
        return row
    nearest_index = int(np.argmin(np.abs(x)))
    closest_x = float(x[nearest_index])
    threshold = 100.0 if len(x) < 5 else 500.0
    eval_x = 0.0 if abs(closest_x) <= threshold else closest_x
    row["nearest_horizontal_wse_m"] = float(y[nearest_index])
    row["nearest_node_id"] = int(retained.iloc[np.flatnonzero(finite)[nearest_index]].node_id)
    row["nearest_node_distance_m"] = abs(closest_x)
    row["evaluation_x_m"] = eval_x
    row["evaluation_mode"] = "obstruction_x0" if eval_x == 0 else "closest_retained_node_bounded"
    try:
        fitted, slope, method = fit_lowess_and_evaluate(x, y, eval_x)
        row.update(fitted_wse_m=fitted, fitted_slope_m_per_m=slope, fit_method=method)
        if not np.isfinite(fitted) or not np.isfinite(slope) or abs(fitted) > 10_000:
            row.update(fit_status="fit_failed", fit_rejection_reason="nonfinite_or_extreme_fitted_endpoint")
        elif row["side"] == "upstream" and slope > 0.1:
            row.update(fit_status="slope_veto", fit_rejection_reason="upstream_slope_above_0p1_m_per_m")
        elif row["side"] == "downstream" and slope < -0.1:
            row.update(fit_status="slope_veto", fit_rejection_reason="downstream_slope_below_minus_0p1_m_per_m")
        else:
            row.update(fit_status="accepted", fit_rejection_reason="")
    except Exception as exc:
        row.update(fit_status="fit_failed", fit_rejection_reason=f"{type(exc).__name__}:{exc}")
    row["observation_time_seconds_since_2000"] = float(pd.to_numeric(retained.node_time, errors="coerce").median())
    row["retained_node_ids"] = ";".join(sorted(set(retained.node_id.astype(str))))
    row["retained_any_ice_gt1"] = bool((pd.to_numeric(retained.ice_clim_f, errors="coerce") > 1).any())
    row["retained_any_quality_degraded_or_worse"] = bool((pd.to_numeric(retained.wse_sm_q, errors="coerce") > 1).any())
    row["retained_any_quality_bad"] = bool((pd.to_numeric(retained.wse_sm_q, errors="coerce") > 2).any())
    return row

def fit_side_ladder(group: pd.DataFrame) -> list[dict[str, object]]:
    """Fit each distinct retained-node mask once, preserving exact level outputs."""
    cached: dict[bytes, dict[str, object]] = {}
    rows = []
    for level in LEVELS:
        key = level_mask(group, level).to_numpy(dtype=np.bool_).tobytes()
        if key not in cached:
            cached[key] = fit_side(group, level)
        row = cached[key].copy()
        row["level"] = level
        rows.append(row)
    return rows

def pair_sides(side_fits: pd.DataFrame, level: str) -> pd.DataFrame:
    keys = [x for x in GROUP if x != "side"] + ["level"]
    inventory = side_fits[keys].drop_duplicates()
    up = side_fits[side_fits.side.eq("upstream")].drop(columns="side")
    down = side_fits[side_fits.side.eq("downstream")].drop(columns="side")
    paired = inventory.merge(up, on=keys, how="left", suffixes=("", "_upstream"))
    paired = paired.merge(down, on=keys, how="left", suffixes=("_upstream", "_downstream"))
    up_ok = paired.fit_status_upstream.eq("accepted")
    dn_ok = paired.fit_status_downstream.eq("accepted")
    paired["pass_status"] = np.select(
        [up_ok & dn_ok, ~up_ok, ~dn_ok],
        ["accepted", "rejected", "rejected"],
        default="rejected",
    )
    paired["pass_rejection_reason"] = np.select(
        [up_ok & dn_ok, ~up_ok, ~dn_ok],
        ["", "upstream:" + paired.fit_rejection_reason_upstream.fillna("side_missing"),
         "downstream:" + paired.fit_rejection_reason_downstream.fillna("side_missing")],
        default="side_missing",
    )
    paired["drop_m"] = paired.nearest_horizontal_wse_m_upstream - paired.nearest_horizontal_wse_m_downstream
    extreme = paired.pass_status.eq("accepted") & paired.drop_m.abs().gt(1000)
    paired.loc[extreme, "pass_status"] = "rejected"
    paired.loc[extreme, "pass_rejection_reason"] = "horizontal_drop_abs_above_1000m"
    paired["signed_difference_retained"] = paired.pass_status.eq("accepted")
    paired["estimator_family"] = "riversp_profile"
    paired["estimator_type"] = "v1p4_horizontal_0_100_fit_gate"
    paired["level"] = level
    return paired

def prior_level_mask(frame: pd.DataFrame, level: str) -> pd.Series:
    finite = np.isfinite(pd.to_numeric(frame.upstream_wse_raw_m, errors="coerce"))
    if level == "L0":
        return finite
    ice = pd.to_numeric(frame.prior_ice_clim_f, errors="coerce")
    ice_ok = ice.isna() | ice.le(1)
    if level == "L1":
        return finite & ice_ok
    quality = pd.to_numeric(frame.prior_quality_f, errors="coerce")
    bits = pd.to_numeric(frame.prior_qual_f_b, errors="coerce")
    if level == "L2":
        return finite & ice_ok & (quality.isna() | quality.le(2)) & (bits.isna() | bits.lt(4_194_304))
    if level == "L2prime":
        return finite & ice_ok & (quality.isna() | quality.le(1)) & (bits.isna() | bits.lt(262_144))
    if level != "L3":
        raise ValueError(level)
    bit_ok = bits.isna() | ((bits.fillna(0).astype("uint64") & np.uint64(8_945_156)) == 0)
    xtrk = pd.to_numeric(frame.prior_xtrk_dist, errors="coerce")
    return (
        finite & ice_ok & bit_ok & (quality.isna() | quality.le(1))
        & (pd.to_numeric(frame.prior_xovr_cal_q, errors="coerce").isna() | pd.to_numeric(frame.prior_xovr_cal_q, errors="coerce").le(1))
        & (pd.to_numeric(frame.prior_dark_frac, errors="coerce").isna() | pd.to_numeric(frame.prior_dark_frac, errors="coerce").le(0.5))
        & (xtrk.isna() | xtrk.abs().between(10_000, 60_000, inclusive="both"))
        & (pd.to_numeric(frame.prior_partial_f, errors="coerce").isna() | pd.to_numeric(frame.prior_partial_f, errors="coerce").le(0))
    )

def pair_prior_tailwater(prior, side_all, levels=("L2prime",)):
    """Pair raw fixed-Prior elevations to accepted tailwater within one hour."""
    prior["prior_base_gate_ok"] = (
        prior.prior_observation_status.eq("successful_observation")
        & prior.obs_association_complete.fillna(False).astype(bool)
        & prior.obs_local_support_pass.fillna(False).astype(bool)
        & prior.obs_selected_product_slot_present.fillna(False).astype(bool)
        & ~prior.fixed_pool_identity_switched.fillna(False).astype(bool)
    )
    prior["prior_time_numeric"] = pd.to_numeric(prior.prior_time, errors="coerce")
    prior["prior_row_key"] = np.arange(len(prior), dtype=np.int64)

    pass_rows = []
    for level in levels:
        sides = side_all[side_all.level.eq(level)].copy()
        accepted = sides[sides.fit_status.eq("accepted")].copy()
        accepted["river_time_numeric"] = pd.to_numeric(
            accepted.observation_time_seconds_since_2000, errors="coerce"
        )
        accepted = accepted.dropna(subset=["river_time_numeric"]).sort_values(["river_time_numeric", "dl_grod_id"])
        left = prior.copy()
        left["prior_gate_ok"] = left.prior_base_gate_ok & prior_level_mask(left, level)
        left = left.sort_values(["prior_time_numeric", "dl_grod_id"])
        matched = pd.merge_asof(
            left,
            accepted,
            left_on="prior_time_numeric",
            right_on="river_time_numeric",
            by="dl_grod_id",
            direction="nearest",
            tolerance=3600.0,
            suffixes=("_prior", "_downstream"),
        )
        matched["level"] = level
        matched["time_offset_seconds"] = matched.river_time_numeric - matched.prior_time_numeric
        matched["pass_status"] = np.select(
            [~matched.prior_gate_ok, matched.river_time_numeric.isna()],
            ["rejected", "rejected"],
            default="accepted",
        )
        matched["pass_rejection_reason"] = np.select(
            [~matched.prior_gate_ok, matched.river_time_numeric.isna()],
            ["prior_or_linked_obs_support_gate_failed", "no_accepted_tailwater_fit_within_one_hour"],
            default="",
        )
        matched["upstream_wse_m"] = pd.to_numeric(matched.upstream_wse_raw_m, errors="coerce")
        matched["downstream_wse_m"] = pd.to_numeric(matched.nearest_horizontal_wse_m, errors="coerce")
        matched["drop_m"] = matched.upstream_wse_m - matched.downstream_wse_m
        invalid = matched.pass_status.eq("accepted") & (
            ~np.isfinite(matched.drop_m) | matched.drop_m.abs().gt(1000)
        )
        matched.loc[invalid, "pass_status"] = "rejected"
        matched.loc[invalid, "pass_rejection_reason"] = "nonfinite_or_abs_horizontal_drop_above_1000m"
        matched["signed_difference_retained"] = matched.pass_status.eq("accepted")
        matched["retained_any_ice_gt1"] = matched.retained_any_ice_gt1.fillna(False) | (pd.to_numeric(matched.prior_ice_clim_f, errors="coerce") > 1)
        matched["retained_any_quality_degraded_or_worse"] = matched.retained_any_quality_degraded_or_worse.fillna(False) | (pd.to_numeric(matched.prior_quality_f, errors="coerce") > 1)
        matched["retained_any_quality_bad"] = matched.retained_any_quality_bad.fillna(False) | (pd.to_numeric(matched.prior_quality_f, errors="coerce") > 2)
        matched["estimator_family"] = "lakesp_prior_riversp_hybrid"
        matched["estimator_type"] = "v1p4_fixed_prior_horizontal_tailwater_0_100_fit_gate"
        pass_rows.append(matched)

    return pd.concat(pass_rows, ignore_index=True)
