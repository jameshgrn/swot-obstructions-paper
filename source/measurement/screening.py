"""Signed pass screening, structural support, one-round MAD and selection."""
from __future__ import annotations

import duckdb
import numpy as np
import pandas as pd


def policy_b_keep(frame: pd.DataFrame, hybrid_upstream: bool = False, row7: bool = False) -> pd.DataFrame:
    data = frame.copy()
    numeric = [
        "upstream_node_count",
        "downstream_node_count",
        "upstream_slope_m_per_m",
        "downstream_slope_m_per_m",
        "drop_m",
    ]
    for column in numeric:
        if column not in data:
            data[column] = np.nan
        data[column] = pd.to_numeric(data[column], errors="coerce")
    if hybrid_upstream and "prior_obs_id" in data:
        hybrid = data.prior_obs_id.notna()
        data.loc[hybrid, "upstream_node_count"] = 2
        data.loc[hybrid, "upstream_slope_m_per_m"] = 0.0
    if row7:
        data["downstream_node_count"] = 2
        data["downstream_slope_m_per_m"] = 0.0
    accepted = (
        data.upstream_node_count.fillna(0).ge(1)
        & data.downstream_node_count.fillna(0).ge(1)
        & np.isfinite(data.drop_m)
        & data.drop_m.abs().le(1000)
        & (
            data.upstream_node_count.eq(1)
            | (
                np.isfinite(data.upstream_slope_m_per_m)
                & data.upstream_slope_m_per_m.le(0.1)
            )
        )
        & (
            data.downstream_node_count.eq(1)
            | (
                np.isfinite(data.downstream_slope_m_per_m)
                & data.downstream_slope_m_per_m.ge(-0.1)
            )
        )
    )
    data = data.loc[accepted].copy()
    if data.empty:
        return data
    pieces = []
    for _, group in data.groupby(["dl_grod_id", "rung"], sort=False):
        values = group.drop_m.to_numpy(float)
        center = float(np.median(values))
        mad = float(np.median(np.abs(values - center)))
        rejected = (
            np.zeros(len(values), dtype=bool)
            if len(values) < 5 or mad == 0
            else np.abs(values - center) > 3 * 1.4826 * mad
        )
        pieces.append(group.loc[~rejected].copy())
    return pd.concat(pieces, ignore_index=True)

def choose_selected_rungs(retained: pd.DataFrame, rates: pd.Series) -> dict[int, str]:
    stats = retained.groupby(["dl_grod_id", "rung"], as_index=False).agg(
        pass_count=("drop_m", "size"),
        median_drop_m=("drop_m", "median"),
    )
    count = stats.pivot(index="dl_grod_id", columns="rung", values="pass_count").fillna(0)
    median = stats.pivot(index="dl_grod_id", columns="rung", values="median_drop_m")
    selected: dict[int, str] = {}
    for obstruction_id in stats.dl_grod_id.unique():
        rate = rates.get(int(obstruction_id), np.nan)
        r2_triggered = bool(pd.notna(rate) and float(rate) >= 0.90)
        source = "R2" if r2_triggered else "R1"
        base_count = float(count.get(source, pd.Series()).get(obstruction_id, 0))
        base_median = median.get(source, pd.Series()).get(obstruction_id, np.nan)
        r3_count = float(count.get("R3", pd.Series()).get(obstruction_id, 0))
        if (
            base_count >= 3
            and pd.notna(base_median)
            and float(base_median) < 0.1
            and r3_count >= 3
        ):
            source = "R3"
        if (
            r2_triggered
            and float(count.get("R1", pd.Series()).get(obstruction_id, 0)) < 3
            and float(count.get("R2", pd.Series()).get(obstruction_id, 0)) < 3
            and r3_count < 3
            and float(count.get("R4", pd.Series()).get(obstruction_id, 0)) > 0
        ):
            source = "R4"
        selected[int(obstruction_id)] = source
    return selected

def exact_candidate(
    frame: pd.DataFrame,
    source: str,
    terminal: pd.DataFrame,
    applicable_ids: set[int] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    columns = ["dl_grod_id", "pass_key", "drop_m"]
    candidate = frame[columns].copy()
    candidate["dl_grod_id"] = pd.to_numeric(candidate.dl_grod_id).astype("int64")
    candidate["drop_m"] = pd.to_numeric(candidate.drop_m, errors="coerce")
    candidate = candidate.loc[np.isfinite(candidate.drop_m)].copy()
    if applicable_ids is not None:
        candidate = candidate.loc[candidate.dl_grod_id.isin(applicable_ids)].copy()
    stats = candidate.groupby("dl_grod_id", as_index=False).agg(
        reconstructed_pass_count=("drop_m", "size"),
        reconstructed_median_drop_m=("drop_m", "median"),
    )
    expected = terminal[["dl_grod_id", "pass_count", "median_drop_m"]].copy()
    expected["dl_grod_id"] = pd.to_numeric(expected.dl_grod_id).astype("int64")
    expected["pass_count"] = pd.to_numeric(expected.pass_count, errors="coerce")
    expected["median_drop_m"] = pd.to_numeric(expected.median_drop_m, errors="coerce")
    stats = stats.merge(expected, on="dl_grod_id", how="inner", validate="one_to_one")
    stats["source"] = source
    stats["exact_count"] = stats.reconstructed_pass_count.eq(stats.pass_count)
    stats["exact_median"] = np.isclose(
        stats.reconstructed_median_drop_m,
        stats.median_drop_m,
        atol=1e-9,
        rtol=0,
    )
    exact_ids = set(
        stats.loc[stats.exact_count & stats.exact_median, "dl_grod_id"].astype(int)
    )
    return candidate.loc[candidate.dl_grod_id.isin(exact_ids)].copy(), stats

def mad(frame: pd.DataFrame, value: str = "drop_m", group: list[str] | None = None) -> pd.DataFrame:
    """Flag one-round outliers while preserving row order and index labels."""
    original_index = frame.index
    frame = frame.reset_index(drop=True).copy()
    frame["valid_head"] = pd.to_numeric(frame[value], errors="coerce").notna() & pd.to_numeric(frame[value], errors="coerce").abs().le(1000)
    frame["mad_rejected"] = False
    frame["mad_center_m"] = np.nan
    frame["mad_m"] = np.nan
    group = group or ["dl_grod_id"]
    for _, idx in frame.loc[frame.valid_head].groupby(group).groups.items():
        v = frame.loc[idx, value].to_numpy(float)
        center = float(np.median(v)); scale = float(np.median(np.abs(v-center)))
        reject = np.zeros(len(v), bool) if len(v) < 5 or scale == 0 else np.abs(v-center) > 3*1.4826*scale
        frame.loc[idx, ["mad_center_m", "mad_m"]] = center, scale
        frame.loc[idx, "mad_rejected"] = reject
    frame["retained"] = frame.valid_head & ~frame.mad_rejected
    frame.index = original_index
    return frame

def aggregate(frame: pd.DataFrame, prefix: str) -> pd.DataFrame:
    rows = []
    for did, g in frame.groupby("dl_grod_id", sort=True):
        keep = g[g.retained]
        rows.append({
            "dl_grod_id": int(did), f"{prefix}_raw_pairs": int(len(g)),
            f"{prefix}_pass_count": int(len(keep)),
            f"{prefix}_median_drop_m": float(keep.drop_m.median()) if len(keep) else np.nan,
            f"{prefix}_mad_rejected_count": int(g.mad_rejected.sum()),
            f"{prefix}_positive_fraction": float((keep.drop_m > 0).mean()) if len(keep) else np.nan,
        })
    return pd.DataFrame(rows)

def gate(summary: pd.DataFrame) -> None:
    duplicate = pd.to_numeric(summary.collapsed_into_dl_grod_id, errors="coerce").notna()
    waterfall = summary.type.astype(str).str.lower().eq("waterfall")
    summary["gate_outcome"] = np.select(
        [summary.snap_distance_m.gt(500), summary.median_drop_m.isna(), summary.pass_count.lt(3),
         summary.median_drop_m.lt(.1), waterfall, duplicate],
        ["gate_snap_gt500", "all_rows_masked", "gate_fewer_than_3_passes",
         "gate_subthreshold_median", "waterfall_separate", "duplicate_collapsed"], default="core")
    summary["candidate_core"] = summary.gate_outcome.eq("core")

def allowed_alternative(preliminary_branch: str, frozen_estimator: object) -> str:
    estimator = str(frozen_estimator)
    if preliminary_branch == "hybrid" and estimator == "riversp_profile_lowess":
        return "riversp_profile"
    if preliminary_branch == "hybrid" and estimator == "riversp_reach_pool":
        return "riversp_pool"
    if preliminary_branch in ("riversp_profile", "riversp_pool") and estimator == "lakesp_riversp_hybrid":
        return "lakesp_prior_riversp_hybrid"
    return ""


def live_policy_b_rates(obstruction_ids: set[int], all_passes: pd.DataFrame) -> pd.Series:
    roster = pd.DataFrame({"dl_grod_id": sorted(obstruction_ids)})
    with duckdb.connect() as connection:
        connection.register("roster", roster)
        connection.register("all_passes", all_passes)
        rates = connection.execute(
            f"""
            WITH accepted AS (
              SELECT p.dl_grod_id,p.acquisition_granule,p.rung
              FROM all_passes p
              JOIN roster r USING(dl_grod_id)
              WHERE p.rung IN ('R1','R4')
                AND coalesce(upstream_node_count,0)>=1
                AND coalesce(downstream_node_count,0)>=1
                AND isfinite(drop_m) AND abs(drop_m)<=1000
                AND (
                  upstream_node_count=1 OR
                  (isfinite(upstream_slope_m_per_m) AND upstream_slope_m_per_m<=0.1)
                )
                AND (
                  downstream_node_count=1 OR
                  (isfinite(downstream_slope_m_per_m) AND downstream_slope_m_per_m>=-0.1)
                )
            ), broad AS (
              SELECT dl_grod_id,acquisition_granule
              FROM accepted WHERE rung='R4'
            ), smooth AS (
              SELECT dl_grod_id,acquisition_granule
              FROM accepted WHERE rung='R1'
            )
            SELECT b.dl_grod_id,
                   avg(CASE WHEN s.acquisition_granule IS NULL THEN 1.0 ELSE 0.0 END)
                     AS live_flag_rate
            FROM broad b
            LEFT JOIN smooth s USING(dl_grod_id,acquisition_granule)
            GROUP BY 1
            """
        ).fetchdf()
    return rates.set_index("dl_grod_id").live_flag_rate
