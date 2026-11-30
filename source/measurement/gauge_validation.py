"""Acquisition matching and fixed-weight gauge validation."""
from __future__ import annotations

import numpy as np
import pandas as pd

WEIGHTS = np.linspace(0.0, 1.0, 11)
REPLICATES = 20_000
SEED = 20260908


def point_metrics(error: np.ndarray) -> dict[str, float]:
    error = np.asarray(error, dtype=float)
    median = np.median(error)
    return {
        "mae_m": float(np.mean(np.abs(error))),
        "median_absolute_error_m": float(np.median(np.abs(error))),
        "nmad_m": float(1.4826 * np.median(np.abs(error - median))),
        "bias_m": float(np.mean(error)),
        "rmse_m": float(np.sqrt(np.mean(error**2))),
    }

def estimate(frame: pd.DataFrame, fitted_weight: float) -> pd.Series:
    return (
        fitted_weight * frame["profile_head_m"]
        + (1.0 - fitted_weight) * frame["horizontal_head_m"]
    )

def site_errors(frame: pd.DataFrame, fitted_weight: float) -> pd.DataFrame:
    work = frame.assign(estimate_m=estimate(frame, fitted_weight))
    sites = (
        work.groupby("facility_key", sort=True)
        .agg(
            acquisitions=("facility_key", "size"),
            estimate_m=("estimate_m", "median"),
            official_head_m=("official_head_m", "median"),
        )
        .reset_index()
    )
    sites["error_m"] = sites["estimate_m"] - sites["official_head_m"]
    return sites

def metric_table(frame: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for weight in WEIGHTS:
        acquisition_error = (estimate(frame, float(weight)) - frame["official_head_m"]).to_numpy(float)
        sites = site_errors(frame, float(weight))
        for aggregation, error in (
            ("acquisition", acquisition_error),
            ("facility_median", sites["error_m"].to_numpy(float)),
        ):
            values = point_metrics(error)
            if aggregation == "facility_median":
                values["pearson_r"] = float(
                    np.corrcoef(sites["estimate_m"], sites["official_head_m"])[0, 1]
                )
            for metric, value in values.items():
                rows.append(
                    {
                        "aggregation": aggregation,
                        "profile_weight": float(weight),
                        "horizontal_weight": float(1.0 - weight),
                        "metric": metric,
                        "estimate": value,
                        "facilities": int(frame["facility_key"].nunique()),
                        "acquisitions": int(len(frame)),
                    }
                )
    return pd.DataFrame(rows)

def clustered_bootstrap(frame: pd.DataFrame) -> pd.DataFrame:
    keys = sorted(frame["facility_key"].unique())
    groups = [frame.loc[frame.facility_key.eq(key)].copy() for key in keys]
    rng = np.random.default_rng(SEED)
    draws = rng.integers(0, len(groups), size=(REPLICATES, len(groups)))
    acquisition_abs: list[list[np.ndarray]] = []
    facility_abs = np.empty((len(WEIGHTS), len(groups)), dtype=float)
    for weight_index, weight in enumerate(WEIGHTS):
        weight_errors: list[np.ndarray] = []
        for group_index, group in enumerate(groups):
            errors = (estimate(group, float(weight)) - group["official_head_m"]).to_numpy(float)
            weight_errors.append(np.abs(errors))
            facility_abs[weight_index, group_index] = abs(
                float(np.median(estimate(group, float(weight))))
                - float(np.median(group["official_head_m"]))
            )
        acquisition_abs.append(weight_errors)

    rows: list[dict[str, object]] = []
    for weight_index, weight in enumerate(WEIGHTS):
        acquisition_delta = np.empty(REPLICATES)
        facility_delta = np.empty(REPLICATES)
        for replicate, sample in enumerate(draws):
            candidate = np.concatenate([acquisition_abs[weight_index][i] for i in sample])
            horizontal = np.concatenate([acquisition_abs[0][i] for i in sample])
            acquisition_delta[replicate] = candidate.mean() - horizontal.mean()
            facility_delta[replicate] = (
                facility_abs[weight_index, sample].mean() - facility_abs[0, sample].mean()
            )
        for aggregation, delta in (
            ("acquisition", acquisition_delta),
            ("facility_median", facility_delta),
        ):
            rows.append(
                {
                    "aggregation": aggregation,
                    "profile_weight": float(weight),
                    "horizontal_weight": float(1.0 - weight),
                    "comparison": "candidate MAE minus horizontal MAE",
                    "delta_mae_m": float(np.mean(delta)),
                    "ci95_low_m": float(np.quantile(delta, 0.025)),
                    "ci95_high_m": float(np.quantile(delta, 0.975)),
                    "probability_candidate_better": float(np.mean(delta < 0.0)),
                    "replicates": REPLICATES,
                    "seed": SEED,
                }
            )
    return pd.DataFrame(rows)

def leave_one_facility_out(frame: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, float]]:
    rows: list[dict[str, object]] = []
    heldout: list[pd.DataFrame] = []
    for key in sorted(frame["facility_key"].unique()):
        train = frame.loc[~frame.facility_key.eq(key)]
        test = frame.loc[frame.facility_key.eq(key)].copy()
        train_mae = [
            float(np.mean(np.abs(estimate(train, float(weight)) - train["official_head_m"])))
            for weight in WEIGHTS
        ]
        selected_weight = float(WEIGHTS[int(np.argmin(train_mae))])
        test["selected_profile_weight"] = selected_weight
        test["selected_estimate_m"] = estimate(test, selected_weight)
        test["horizontal_estimate_m"] = test["horizontal_head_m"]
        heldout.append(test)
        rows.append(
            {
                "facility_key": key,
                "acquisitions": int(len(test)),
                "training_selected_profile_weight": selected_weight,
                "training_selected_horizontal_weight": 1.0 - selected_weight,
                "heldout_selected_mae_m": float(
                    np.mean(np.abs(test["selected_estimate_m"] - test["official_head_m"]))
                ),
                "heldout_horizontal_mae_m": float(
                    np.mean(np.abs(test["horizontal_estimate_m"] - test["official_head_m"]))
                ),
            }
        )
    joined = pd.concat(heldout, ignore_index=True)
    selected_error = joined["selected_estimate_m"] - joined["official_head_m"]
    horizontal_error = joined["horizontal_estimate_m"] - joined["official_head_m"]
    summary = {
        "selected_acquisition_mae_m": float(np.mean(np.abs(selected_error))),
        "horizontal_acquisition_mae_m": float(np.mean(np.abs(horizontal_error))),
        "folds_selecting_horizontal": int(
            np.isclose(pd.DataFrame(rows)["training_selected_profile_weight"], 0.0).sum()
        ),
    }
    return pd.DataFrame(rows), summary

def holdout_rescore(
    candidate_passes: pd.DataFrame, split: pd.DataFrame, official: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    split = split.copy()
    split["dl_grod_id"] = split.facility_key.str.rsplit("|", n=1).str[-1].astype("int64")
    official = official[["dl_grod_id", "facility_key", "swot_datetime", "official_head_m"]].copy()
    official["reference_time"] = pd.to_datetime(
        official.swot_datetime, utc=True, errors="coerce"
    ).astype("datetime64[ns, UTC]")
    official["official_head_m"] = pd.to_numeric(
        official.official_head_m, errors="coerce"
    )
    official = official.dropna(subset=["reference_time", "official_head_m"])
    acquisitions = candidate_passes.merge(
        split[["dl_grod_id", "facility_key", "partition"]],
        on="dl_grod_id",
        how="inner",
        validate="many_to_one",
    )




    epoch = pd.Timestamp("2000-01-01", tz="UTC")
    original_seconds = pd.to_numeric(
        acquisitions.observation_time_seconds_since_2000, errors="coerce"
    )
    t_start_time = pd.to_datetime(
        acquisitions.get(
            "t_start",
            pd.Series(pd.NaT, index=acquisitions.index, dtype="datetime64[ns, UTC]"),
        ),
        utc=True,
        errors="coerce",
    )
    backfill = original_seconds.isna() & t_start_time.notna()
    acquisitions["observation_time_seconds_since_2000"] = original_seconds
    acquisitions.loc[backfill, "observation_time_seconds_since_2000"] = (
        t_start_time.loc[backfill] - epoch
    ).dt.total_seconds()
    acquisitions["measurement_time"] = epoch + pd.to_timedelta(
        acquisitions.observation_time_seconds_since_2000, unit="s"
    )
    acquisitions["measurement_time"] = acquisitions.measurement_time.astype("datetime64[ns, UTC]")
    acquisitions["measurement_time_source"] = np.where(
        backfill,
        "t_start_backfill",
        np.where(original_seconds.notna(), "observation_time_seconds_since_2000", ""),
    )
    acquisitions = acquisitions.dropna(subset=["measurement_time", "drop_m"])
    empty_matches = acquisitions.iloc[0:0].copy()
    empty_matches["reference_time"] = pd.Series(dtype="datetime64[ns, UTC]")
    empty_matches["official_head_m"] = pd.Series(dtype=float)
    rows = []
    matches = []
    for config in ["R1_core_config", "R2_slice"]:
        x = acquisitions[acquisitions.holdout_config.eq(config)].copy()
        for did, group in x.groupby("dl_grod_id", sort=False):
            ref = official[official.dl_grod_id.astype(int).eq(int(did))].sort_values(
                "reference_time"
            )
            if ref.empty:
                continue
            new = group.sort_values("measurement_time")
            matched = pd.merge_asof(
                new,
                ref[["reference_time", "official_head_m"]],
                left_on="measurement_time",
                right_on="reference_time",
                direction="nearest",
                tolerance=pd.Timedelta(hours=1),
            ).dropna(subset=["official_head_m"])
            if len(matched):
                matched["holdout_config"] = config
                matches.append(matched)
        m = pd.concat(matches, ignore_index=True) if matches else empty_matches.copy()
        m = m[m.holdout_config.eq(config)] if len(m) else m
        for partition in ["all_27", "holdout_9"]:
            z = m if partition == "all_27" else m[m.partition.eq("holdout")]
            error = z.drop_m - z.official_head_m if len(z) else pd.Series(dtype=float)
            site = (
                z.groupby("facility_key")[["drop_m", "official_head_m"]].median()
                if len(z)
                else pd.DataFrame()
            )
            rows.append({
                "config": config,
                "partition": partition,
                "facilities": int(z.facility_key.nunique()) if len(z) else 0,
                "acquisitions": int(len(z)),
                "acquisition_mae_m": float(error.abs().mean()) if len(error) else np.nan,
                "site_median_mae_m": float((site.drop_m-site.official_head_m).abs().mean()) if len(site) else np.nan,
            })
    return pd.DataFrame(rows), pd.concat(matches, ignore_index=True) if matches else empty_matches


def validation_statistic_bootstrap(frame, seed=20260908, replicates=20_000):
    """Facility-clustered percentile intervals for pooled MAE and median absolute error.

    Keep every acquisition belonging to each sampled facility, including repeat
    copies when its facility is drawn more than once. Facilities are ordered by
    their key. Endpoints use the 2.5th and 97.5th percentiles.
    """
    groups = [np.abs(g.horizontal_error_m.to_numpy()) for _, g in frame.groupby('facility_key', sort=True)]
    rng = np.random.default_rng(seed)
    boot = np.empty((replicates, 2))
    for i in range(len(boot)):
        sample = np.concatenate([groups[j] for j in rng.integers(0, len(groups), len(groups))])
        boot[i] = np.mean(sample), np.median(sample)
    ci = np.quantile(boot, [.025, .975], axis=0)
    return {'mae_interval_m': ci[:, 0], 'median_absolute_error_interval_m': ci[:, 1]}
