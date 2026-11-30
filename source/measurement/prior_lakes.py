"""Raw-WSE HALF wrapper and fixed-Prior hybrid acceptance."""
from __future__ import annotations

import numpy as np
import pandas as pd

SENTINEL = -999_999_999_999.0


def run_half_filter(frame: pd.DataFrame, half) -> tuple[pd.DataFrame, dict]:
    'Apply strict, lenient, then Tukey HALF settings, retaining source WSE without cross-pass adjustment.'
    data = frame.copy().reset_index(drop=True)
    data["index_col"] = np.arange(len(data), dtype=int)
    data = data.loc[
        data["time"].notna()
        & data["lake_wse"].notna()
        & data["time"].ne(SENTINEL)
        & data["lake_wse"].ne(SENTINEL)
    ].copy()
    if data.empty:
        return data.assign(half_filter_flag=pd.Series(dtype=int)), {
            "attempt": "no_data", "status": "no_data", "input": 0,
            "evaluated_unique_time": 0, "duplicate_exact_time_rows": 0,
            "duplicate_exact_time_groups": 0, "retained": 0, "iterations": [],
        }

    rename_for_half = {
        "lake_wse": "wse", "lake_wse_u": "wse_u", "lake_wse_std": "wse_std",
        "lake_area_total": "area_total",
        "lake_quality_f": "quality_f", "lake_xovr_cal_q": "xovr_cal_q",
        "lake_qual_f_b": "qual_f_b", "lake_partial_f": "partial_f",
        "lake_ice_clim_f": "ice_clim_f", "lake_dark_frac": "dark_frac",
        "lake_crid": "crid", "lake_time_str": "time_str",
        "lake_granule": "granule",
    }
    evaluation_data = data.rename(columns=rename_for_half).copy()
    for column in ["wse_u", "wse_std", "xtrk_dist"]:
        values = pd.to_numeric(evaluation_data[column], errors="coerce")
        evaluation_data[column] = values.mask(values.eq(SENTINEL), np.nan)
    for column in ["quality_f", "xovr_cal_q", "ice_clim_f"]:
        evaluation_data[column] = pd.to_numeric(evaluation_data[column], errors="coerce")
    evaluation_data["cycle_id"] = pd.to_numeric(evaluation_data["cycle"], errors="coerce")
    evaluation_data["pass_id"] = pd.to_numeric(evaluation_data["pass"], errors="coerce")
    evaluation_data["collection_shortname"] = "SWOT_L2_HR_LakeSP_D"
    evaluation_data["datetime"] = pd.to_datetime(
        evaluation_data["time"], unit="s", origin=pd.Timestamp("2000-01-01")
    )
    evaluation_data = evaluation_data.sort_values("time", kind="mergesort")
    duplicate_time_rows = int(
        evaluation_data.duplicated(subset="time", keep=False).sum()
    )
    duplicate_time_groups = int(
        evaluation_data.loc[
            evaluation_data.duplicated(subset="time", keep=False), "time"
        ].nunique()
    )
    evaluation = evaluation_data.drop_duplicates(subset="time", keep="first").copy()

    new_version_suffix = '(crid.str.endswith("C2") | crid.str.match(".*D.$"))'
    conservative_sql = (
        f'((xovr_cal_q < 1) & ((quality_f < 1) | '
        f'((quality_f == 1) & {new_version_suffix})))'
    )
    thresholds = half.calibrate_heuristic_thresholds(
        evaluation, conservative_sql,
        by_crid_scenario=[False, False, False],
        by_pass_id=[False, False, True],
        by_ice=[True, True, True],
    )
    start = evaluation["datetime"].min().strftime("%Y-%m-%dT%H:%M:%SZ")
    end = evaluation["datetime"].max().strftime("%Y-%m-%dT%H:%M:%SZ")
    rules_free = ["ice-free", "ice-free", "not apply"]
    rules_covered = ["ice-free", "ice-free", "not apply"]

    filtered, iterations, status, _, _ = half.apply_customized_filter(
        evaluation, thresholds,
        wse_std_threshold_bounds=[0, 3], wse_u_threshold_bounds=[0, 0.5],
        xtrk_dist_threshold_bounds=[0, 75000], wse_std_ice_min=3,
        wse_u_ice_min=0.1, allow_major_gap="no", max_temporal_gap=90,
        min_temporal_range=365, rules_for_ice_free_data=rules_free,
        rules_for_ice_covered_data=rules_covered, gauge_df=None,
        plot_period=[start, end], apply_low_pass_filter="yes",
        evaluating_at_full_data="no", r2_filter="yes", filter_type="savgol",
        z_score_thresholds=[2.576, 3.5], maximum_residual_spreads=[0.07, 0.05],
        show_filtering_evolution="no",
    )
    attempt = "1_strict"
    if status == "fail":
        filtered, iterations, status, _, _ = half.apply_customized_filter(
            evaluation, thresholds,
            wse_std_threshold_bounds=[0.5, 5], wse_u_threshold_bounds=[0.1, 0.5],
            xtrk_dist_threshold_bounds=[0, 75000], wse_std_ice_min=5,
            wse_u_ice_min=0.1, allow_major_gap="yes", max_temporal_gap=90,
            min_temporal_range=365, rules_for_ice_free_data=rules_free,
            rules_for_ice_covered_data=rules_covered, gauge_df=None,
            plot_period=[start, end], apply_low_pass_filter="yes",
            evaluating_at_full_data="no", r2_filter="yes", filter_type="savgol",
            z_score_thresholds=[2.576, 3.5], maximum_residual_spreads=[0.07, 0.05],
            show_filtering_evolution="no",
        )
        attempt = "2_lenient"
    if status == "fail":
        baseline_sql = '(quality_f == 0) & (xovr_cal_q == 0) & (ice_clim_f < 2)'
        filtered, n_iterations, status = half.apply_baseline_tukey_filter(
            evaluation, baseline_sql, multiplier=3, lower_q=0.25,
            upper_q=0.75, iteration_n=5,
        )
        iterations = [n_iterations, -2]
        attempt = "3_tukey"
    if status == "fail":
        filtered = evaluation.iloc[0:0].copy()
        attempt = "4_none"

    retained_ids = set(
        pd.to_numeric(filtered["index_col"], errors="coerce").dropna().astype(int)
    )
    data["half_filter_flag"] = data["index_col"].isin(retained_ids).astype(int)
    data["half_filter_attempt"] = attempt
    return data, {
        "attempt": attempt, "status": status, "input": int(len(data)),
        "evaluated_unique_time": int(len(evaluation)),
        "duplicate_exact_time_rows": duplicate_time_rows,
        "duplicate_exact_time_groups": duplicate_time_groups,
        "retained": int(data["half_filter_flag"].sum()),
        "iterations": [int(value) for value in iterations],
    }

def truth(value: pd.Series) -> pd.Series:
    return value.fillna(False).astype(bool)

def mad_one_round(frame: pd.DataFrame, accept_col: str) -> pd.DataFrame:
    """Apply one accepted-row MAD screen without changing acquisition identity."""
    out = frame.copy()
    valid = truth(out[accept_col])
    d = out.loc[valid, ["dl_grod_id", "drop_m"]].copy()
    d.index = np.flatnonzero(valid.to_numpy())
    d = d.loc[np.isfinite(d.drop_m)].copy()
    g = d.groupby("dl_grod_id").drop_m
    med = g.transform("median")
    cnt = g.transform("size")
    mad = (d.drop_m - med).abs().groupby(d.dl_grod_id).transform("median")
    reject = (cnt >= 5) & (mad > 0) & ((d.drop_m - med).abs() > 3 * 1.4826 * mad)
    d["mad_rejected"] = reject
    d["mad_center_m"] = med
    d["mad_m"] = mad
    d["mad_input_count"] = cnt
    statistics = d[["mad_rejected", "mad_center_m", "mad_m", "mad_input_count"]].reindex(range(len(out)))
    for column in statistics:
        out[column] = statistics[column].to_numpy()
    out["mad_rejected"] = truth(out.mad_rejected)
    out["half_mad_accepted"] = truth(out[accept_col]) & ~out.mad_rejected
    return out

def make_hybrid_passes(fresh: pd.DataFrame, hybrid: pd.DataFrame, *, mad_filter=mad_one_round) -> pd.DataFrame:
    """Build hybrid passes, using the corrected row-preserving MAD by default."""
    hybrid = hybrid.loc[hybrid.level.eq("L2prime")].copy()
    key = ["selected_prior_lake_id", "prior_granule", "prior_obs_id", "prior_time", "prior_wse"]
    flag_map = fresh[key + ["half_filter_flag", "half_filter_attempt"]].drop_duplicates(key).rename(columns={
        "half_filter_flag": "half_filter_flag_restored", "half_filter_attempt": "half_filter_attempt_restored"})
    hybrid = hybrid.drop(columns=[c for c in ["half_filter_flag", "half_filter_attempt"] if c in hybrid]).merge(flag_map, on=key, how="left", validate="m:1")
    successful = hybrid.prior_observation_status.eq("successful_observation")
    if hybrid.loc[successful, "half_filter_flag_restored"].isna().any():
        raise RuntimeError("STOP: successful hybrid Prior rows missing a reproduced HALF flag")
    prior_ok = truth(hybrid.prior_base_gate_ok) & hybrid.half_filter_flag_restored.eq(1)
    tailwater_ok = hybrid.river_time_numeric.notna()
    finite_drop = np.isfinite(hybrid.drop_m) & hybrid.drop_m.abs().le(1000)
    hybrid["translated_ladder_l2prime_accepted"] = hybrid.pass_status.eq("accepted")
    hybrid["half_surface_accepted"] = prior_ok & tailwater_ok & finite_drop
    hybrid["half_surface_reason"] = np.select(
        [~prior_ok, ~tailwater_ok, ~finite_drop],
        ["half_v1_or_linked_obs_support_gate_failed", "no_accepted_tailwater_fit_within_one_hour", "nonfinite_or_abs_horizontal_drop_above_1000m"],
        default="accepted",
    )
    hybrid = mad_filter(hybrid, "half_surface_accepted")
    cols = ["dl_grod_id", "level", "prior_granule", "prior_obs_id", "prior_time", "prior_wse", "selected_prior_lake_id", "drop_m", "pass_status", "pass_rejection_reason", "translated_ladder_l2prime_accepted", "half_filter_flag_restored", "half_filter_attempt_restored", "half_surface_accepted", "half_surface_reason", "mad_rejected", "half_mad_accepted", "mad_center_m", "mad_m", "mad_input_count", "river_time_numeric", "fit_status"]
    return hybrid
