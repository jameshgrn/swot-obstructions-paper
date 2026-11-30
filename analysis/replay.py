"""Recalculate summaries from saved, paired joint simulations.

This is a replay of existing realizations, not fresh fitting or resampling.
Costs and recovery remain paired by simulation ID before ratios and quantiles.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

QUANTILES = (.05, .50, .95)
LABELS = ("p05", "p50", "p95")
THRESHOLDS = (0., 2., 7.6, 15., 20., 40.)


def add_quantiles(target, prefix, values, suffix=""):
    for label, column in zip(LABELS, np.quantile(values, QUANTILES, axis=0), strict=True):
        target[f"{prefix}{label}{suffix}"] = column


def joint_summaries(saved):
    grid = saved["height_threshold_m"]
    cost_grid = saved["cost_height_threshold_m"]
    if not np.array_equal(grid[:len(cost_grid)], cost_grid):
        raise ValueError("Cost thresholds must be a prefix of the physical threshold grid")
    if not np.array_equal(saved["simulation_id"], np.arange(len(saved["simulation_id"]))):
        raise ValueError("Simulation IDs must retain their original order")
    below, above = saved["recovery_below_pct"], saved["recovery_at_or_above_pct"]
    cost = saved["removal_cost_usd_2020"]
    gain = below[:, :len(cost_grid)]
    at = [int(np.flatnonzero(cost_grid == h)[0]) for h in THRESHOLDS]
    cshare, gshare = cost / cost[:, at[-1], None], gain / gain[:, at[-1], None]
    curve = {"height_threshold_m": cost_grid}
    add_quantiles(curve, "removal_cost_", cost, "_usd_2020")
    add_quantiles(curve, "recovery_", gain, "_pct")
    add_quantiles(curve, "cost_share_below40_", cshare, "_fraction")
    add_quantiles(curve, "recovery_share_below40_", gshare, "_fraction")

    counts = saved["obstruction_count_below"]
    total = saved["obstruction_count"][:, None]
    if (counts < 0).any() or (counts > total).any() or (np.diff(counts, axis=1) < 0).any():
        raise ValueError("Invalid simulated removal counts")
    joint = {"height_threshold_m": grid}
    add_quantiles(joint, "obstruction_count_below_", counts)
    add_quantiles(joint, "obstruction_count_at_or_above_", total - counts)
    add_quantiles(joint, "recovery_requiring_both_", saved["recovery_requiring_both_pct"], "_pct")
    physical = {"height_threshold_m": grid}
    add_quantiles(physical, "recovery_below_", below, "_pct")
    add_quantiles(physical, "recovery_at_or_above_", above, "_pct")
    add_quantiles(physical, "removed_share_", counts / total * 100, "_pct")

    dc, dg = np.diff(cost[:, at], axis=1), np.diff(gain[:, at], axis=1)
    if (dc < 0).any() or (dg <= 0).any():
        raise ValueError("Incremental programs require nonnegative cost and positive recovery")
    incremental = {"lower_height_m": THRESHOLDS[:-1], "upper_height_m": THRESHOLDS[1:]}
    add_quantiles(incremental, "incremental_cost_", dc, "_usd_2020")
    add_quantiles(incremental, "incremental_global_recovery_", dg, "_pct")
    add_quantiles(incremental, "incremental_cost_per_recovery_point_", dc / dg, "_usd_2020")
    per_point = {"height_threshold_m": THRESHOLDS[1:]}
    add_quantiles(per_point, "cost_per_recovery_point_", cost[:, at[1:]] / gain[:, at[1:]], "_usd_2020")

    cq, gq = np.quantile(cshare, QUANTILES, axis=0), np.quantile(gshare, QUANTILES, axis=0)
    c, g = np.diff(cq[1, at]) * 100, np.diff(gq[1, at]) * 100
    ratios = np.diff(gshare[:, at], axis=1) / np.diff(cshare[:, at], axis=1)
    shares = {
        "height_band_m": ["<2", "2-7.6", "7.6-15", "15-20", "20-40"],
        "recovery_share_pct": g, "cost_share_pct": c,
        "recovery_cost_share_ratio": g / c,
        "recovery_cost_share_ratio_p05": np.quantile(ratios, .05, axis=0),
        "recovery_cost_share_ratio_p95": np.quantile(ratios, .95, axis=0),
    }
    index = at[2]
    global_draws = {
        "simulation_id": saved["simulation_id"],
        "removal_cost_billion_usd_2020": cost[:, index] / 1e9,
        "recovery_pct": gain[:, index],
        "cost_per_recovery_point_billion_usd_2020": cost[:, index] / 1e9 / gain[:, index],
    }
    return {name: pd.DataFrame(values) for name, values in {
        "cost_recovery_curves": curve, "joint_connectivity_summary": joint,
        "physical_recovery_curves": physical, "incremental_removal_costs": incremental,
        "program_cost_per_recovery_point": per_point,
        "incremental_gain_cost_shares": shares,
        "global_joint_cost_gain_draws": global_draws,
    }.items()}
