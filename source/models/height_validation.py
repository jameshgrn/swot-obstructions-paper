"""Conditional quantiles and facility-weighted coverage of held-out records."""
from __future__ import annotations
import numpy as np
import pandas as pd
from .height_model import predict_pooled
BW = 0.35
def facility_record_weights(frame: pd.DataFrame) -> np.ndarray:
    """Each facility has total base weight one across its retained rows."""
    return (1.0 / frame.groupby("facility").facility.transform("size")).to_numpy(float)


def conditional_weights(frame: pd.DataFrame, head_m: float,
                        bootstrap_counts: np.ndarray | None = None,
                        facility_index: dict[object, int] | None = None) -> np.ndarray:
    """Complete Gaussian log-head weights; no nearest-k truncation."""
    log_distance = (np.log(frame.head_m.to_numpy(float)) - np.log(head_m)) / BW
    log_kernel = -.5 * log_distance * log_distance
    log_kernel -= log_kernel.max()
    weights = np.exp(log_kernel) * facility_record_weights(frame)
    if bootstrap_counts is not None:
        assert facility_index is not None
        counts = frame.facility.map(facility_index).map(
            lambda i: bootstrap_counts[int(i)]).to_numpy(float)
        weights *= counts
    total = weights.sum(dtype=np.float64)
    if total <= 0:
        raise AssertionError("conditional residual weights sum to zero")
    return weights / total


def discrete_inverse(values: np.ndarray, weights: np.ndarray,
                     probabilities: tuple[float, ...] = (.05, .50, .95)) -> np.ndarray:
    """Left-continuous weighted empirical inverse CDF."""
    order = np.argsort(values, kind="stable")
    values = values[order]
    cumulative = np.cumsum(weights[order], dtype=np.float64)
    cumulative /= cumulative[-1]
    return np.asarray([
        values[min(np.searchsorted(cumulative, p, side="left"), len(values) - 1)]
        for p in probabilities
    ])


def conditional_quantiles(frame: pd.DataFrame, heads: np.ndarray) -> tuple[np.ndarray, dict]:
    residual = frame.log_residual.to_numpy(float)
    quantiles = np.empty((len(heads), 3), dtype=float)
    normalization_error = 0.0
    effective = []
    negligible_mass = []
    source_mass = []
    sources = sorted(frame.source.unique())
    for j, head in enumerate(heads):
        weights = conditional_weights(frame, float(head))
        normalization_error = max(normalization_error, abs(float(weights.sum()) - 1.0))
        quantiles[j] = discrete_inverse(residual, weights)
        effective.append(1.0 / float(weights @ weights))
        negligible_mass.append(float(weights[weights < 1e-15].sum()))
        source_mass.append({source: float(weights[frame.source.eq(source).to_numpy()].sum())
                            for source in sources})
    diagnostics = {
        "maximum_absolute_normalization_error": normalization_error,
        "effective_record_count_min_median_max": [float(np.min(effective)),
                                                    float(np.median(effective)),
                                                    float(np.max(effective))],
        "maximum_total_probability_in_individual_weights_below_1e_15": float(max(negligible_mass)),
        "source_probability_mass_at_grid_endpoints": {
            "low_head": source_mass[0], "high_head": source_mass[-1]},
    }
    return quantiles, diagnostics


def summarize_coverage(predictions: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for method, group in predictions.groupby("method", sort=False):
        for source in ["All"] + sorted(predictions.source.unique()):
            z = group if source == "All" else group[group.source.eq(source)]
            if z.empty:
                continue



            facility_coverage = z.groupby("facility", sort=False).covered.mean()
            facility_log_width = z.assign(
                log_width=np.log(z.upper_m / z.lower_m)).groupby(
                    "facility", sort=False).log_width.mean()
            rows.append({
                "method": method, "source": source,
                "facilities_unique_across_repeats": int(z.facility.nunique()),
                "heldout_rows_across_repeats": int(len(z)),
                "facility_weighted_coverage_pct": float(100 * facility_coverage.mean()),
                "median_row_width_factor": float(np.median(z.upper_m / z.lower_m)),
                "geometric_mean_facility_width_factor": float(np.exp(facility_log_width.mean())),
            })
    return pd.DataFrame(rows)
