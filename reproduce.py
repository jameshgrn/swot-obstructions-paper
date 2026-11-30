#!/usr/bin/env python3
"""Reproduce central calculations and check them against the released data."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd
import scipy

from analysis.connectivity import RiverNetwork
from analysis.models import removal_cost, structural_height
from analysis.replay import joint_summaries

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data" / "Data_S1"
IDENTIFIERS = ("obstruction_id", "source_record_id", "record_id", "project_id", "facility_id",
               "subnetwork_id", "snapped_reach_id", "reach_id", "dl_grod_id")


def read(name):
    return pd.read_csv(DATA / f"{name}.csv", dtype={k: str for k in IDENTIFIERS}, float_precision="round_trip")


def verify_files():
    checked = 0
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        expected, filename = line.split("  ", 1)
        path = ROOT / filename
        if not path.is_relative_to(ROOT) or ".." in Path(filename).parts:
            raise ValueError(f"Invalid checksum path: {filename}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"File differs from this release: {filename}")
        checked += 1
    for dictionary in DATA.glob("*_dictionary.csv"):
        with dictionary.open(encoding="utf-8", newline="") as stream:
            columns = [row["column"] for row in csv.DictReader(stream)]
        table = dictionary.with_name(dictionary.name.replace("_dictionary.csv", ".csv"))
        with table.open(encoding="utf-8", newline="") as stream:
            header = next(csv.reader(stream))
        if columns != header:
            raise ValueError(f"Dictionary does not match table: {table.name}")
    return checked


def check_numeric(actual, expected, *, rtol=2e-10, atol=2e-8):
    np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol, equal_nan=True)


def compare_table(name, actual):
    expected = read(name)
    keys = {"height_threshold_m", "simulation_id", "lower_height_m", "upper_height_m", "height_band_m"}
    if "height_threshold_m" in actual:
        expected = expected[expected.height_threshold_m.isin(actual.height_threshold_m)]
    if len(actual) != len(expected):
        raise ValueError(f"Row-count mismatch: {name}")
    if set(actual.columns) != set(expected.columns):
        raise ValueError(f"Column mismatch: {name}")
    for column in expected:
        if column in keys:
            if actual[column].tolist() != expected[column].tolist():
                raise ValueError(f"Row keys differ: {name}.{column}")
        else:
            check_numeric(actual[column], expected[column], atol=2e-5 if "usd_2020" in column else 2e-8)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    checked = verify_files()
    output = args.output_dir.resolve()
    if output == ROOT or output.is_relative_to(ROOT / "data") or output.is_relative_to(ROOT / "analysis"):
        raise ValueError("Choose a results directory outside the release inputs and code")
    if output.exists():
        raise FileExistsError(f"Choose a new output directory to preserve earlier results: {output}")
    network = read("network_obstructions")
    height_model = json.loads((ROOT / "data/models/structural_height.json").read_text())
    cost_model = json.loads((ROOT / "data/models/removal_cost.json").read_text())
    inferred = network.height_source.eq("pooled_model")
    height = structural_height(network.loc[inferred, "hydraulic_head_m"], height_model)
    check_numeric(height, network.loc[inferred, "structural_height_m"], rtol=1e-12, atol=1e-12)
    feature_columns = ["structural_height_m", "upstream_area_km2", "mean_discharge_m3_s",
                       "road_density_m_per_km2", "riveratlas_flow_variability_ratio"]
    price = removal_cost(network[feature_columns].to_numpy(float), cost_model,
                         network.construction_multiplier_central.to_numpy(float))
    check_numeric(price, network.predicted_removal_cost_usd_2020, rtol=2e-12, atol=2e-5)
    print(f"Model application checked: {len(height):,} inferred heights and {len(price):,} removal costs.")

    graph = RiverNetwork(ROOT / "data/graph", network)
    expected = read("central_scenario_curves")
    central = graph.curves(expected.height_threshold_m)
    for column in ("recovery_below_pct", "recovery_at_or_above_pct"):
        check_numeric(central[column], expected[column])
    heights = network.structural_height_m.to_numpy(float)
    central["removal_cost_usd_2020"] = [price[heights < h].sum() if h <= 40 else np.nan for h in central.height_threshold_m]
    check_numeric(central.removal_cost_usd_2020, expected.removal_cost_usd_2020, atol=2e-4)
    focal = graph.focal_gains().set_index("obstruction_id")
    check_numeric(focal.loc[network.obstruction_id, "focal_gain (g_i)"], network["focal_gain (g_i)"],
                  rtol=2e-10, atol=1e-14)
    balance = graph.balance_height()
    observed = read("hydrography_comparison").set_index("hydrography").loc["SWORD"]
    check_numeric(balance, observed.balance_height_m, rtol=0, atol=1e-12)
    check_numeric(graph.system_lengths.sum(), observed.network_length_km)
    for threshold, column in [(7.6, "recovery_below_7_6_m_pct"), (40., "recovery_below_40_m_pct")]:
        check_numeric(graph.at([threshold]).recovery_below_pct.iloc[0], observed[column])
    gains = graph.at([15., 40.]).recovery_below_pct.to_numpy()
    check_numeric(gains[0] / gains[1], observed.recovery_share_below_15_of_below_40)
    check_numeric(price[heights < 15].sum() / price[heights < 40].sum(), observed.cost_share_below_15_of_below_40)
    print(f"Connectivity checked: {len(central):,} central thresholds and {len(focal):,} single-obstruction gains.")

    with np.load(ROOT / "data/joint_simulations.npz", allow_pickle=False) as saved:
        replayed = joint_summaries(saved)
        n_simulations = len(saved["simulation_id"])
        manuscript_draws = pd.read_csv(ROOT / "data/manuscript_summary_draws.csv", float_precision="round_trip")
        np.testing.assert_array_equal(manuscript_draws.simulation_id, saved["simulation_id"])
        crossings = np.diff(np.signbit(saved["recovery_below_pct"] - saved["recovery_at_or_above_pct"]), axis=1)
        np.testing.assert_array_equal(crossings.sum(axis=1), np.ones(n_simulations, dtype=int))
        lower = saved["height_threshold_m"][crossings.argmax(axis=1)]
        if not manuscript_draws.balance_height_m.between(lower, lower + .1 + 1e-10).all():
            raise ValueError("A refined balance height lies outside its saved crossing interval")
    count_columns = ["superfragmenter_count_below_7_6_m", "superfragmenter_count_at_or_above_7_6_m"]
    membership_count = int(network.focal_gain_rank.le(217).sum())
    if membership_count != 217:
        raise ValueError("The fixed superfragmenter set must contain 217 obstructions")
    counts = manuscript_draws[count_columns].to_numpy(float)
    if not np.isfinite(counts).all() or (counts < 0).any() or not np.equal(counts, np.floor(counts)).all() or (counts.sum(axis=1) > membership_count).any():
        raise ValueError("Invalid saved superfragmenter counts")
    for name, table in replayed.items():
        compare_table(name, table)
    print(f"Saved joint simulations checked: {n_simulations:,} realizations, seven reconstructed tables.")

    acquisitions = read("gauge_acquisitions")
    facilities = read("gauge_facilities").set_index("facility_id")
    error = acquisitions.swot_head_m - acquisitions.gauge_head_m
    check_numeric(error, acquisitions.error_m, rtol=0, atol=1e-10)
    check_numeric(abs(error), acquisitions.absolute_error_m, rtol=0, atol=1e-10)
    gauge = acquisitions.assign(_error=abs(error)).groupby("facility_id").agg(
        acquisition_count=("_error", "size"), mean_absolute_error_m=("_error", "mean"),
        median_absolute_error_m=("_error", "median"), gauge_head_median_m=("gauge_head_m", "median"),
        swot_head_median_m=("swot_head_m", "median"))
    for column in gauge:
        check_numeric(gauge[column], facilities.loc[gauge.index, column])

    permutation = read("permutation_results")
    hydrographies = read("hydrography_comparison").set_index("hydrography")
    permutation_rows = []
    for name, group in permutation.groupby("hydrography", sort=False):
        column = "balance_height_m"
        values = group[column].to_numpy(float)
        observed_balance = hydrographies.at[name, column]
        exceeds = int((values >= observed_balance).sum())
        permutation_rows.append({"hydrography": name, "permutation_count": len(values),
            "observed_balance_height_m": float(observed_balance), "mean_m": float(values.mean()),
            "sample_sd_m": float(values.std(ddof=1)), "minimum_m": float(values.min()),
            "p05_m": float(np.quantile(values, .05)), "p50_m": float(np.quantile(values, .5)),
            "p95_m": float(np.quantile(values, .95)), "maximum_m": float(values.max()),
            "at_or_above_observed": exceeds, "one_sided_probability": (exceeds + 1) / (len(values) + 1)})

    predictions = read("cost_validation_predictions")
    cost_records = read("removal_cost_records").set_index("record_id", verify_integrity=True)
    if not set(predictions.record_id).issubset(cost_records.index):
        raise ValueError("Validation predictions do not join to the cost records")
    validation_rows = []
    for (scheme, repeat), group in predictions.groupby(["validation_scheme", "validation_repeat"], sort=False):
        y, p = group.reported_cost_usd_2020.to_numpy(), group.predicted_cost_usd_2020.to_numpy()
        if group.record_id.duplicated().any():
            raise ValueError("A validation record occurs twice within the same repeat")
        projects = group.groupby("project_id").agg(reported=("reported_cost_usd_2020", "sum"),
                                                   predicted=("predicted_cost_usd_2020", "sum"))
        for view, observed_y, predicted_y in [("record", y, p),
                                             ("represented_project_total", projects.reported.to_numpy(), projects.predicted.to_numpy())]:
            r2 = 1 - np.sum((predicted_y - observed_y) ** 2) / np.sum((observed_y - observed_y.mean()) ** 2)
            validation_rows.append({"validation_scheme": scheme, "validation_repeat": int(repeat),
                "view": view, "records": len(y), "projects": group.project_id.nunique(),
                "mean_absolute_error_usd_2020": float(np.mean(abs(predicted_y - observed_y))),
                "r_squared": float(r2)})

    measurements = read("measurements")
    continents = {"1": "Africa", "2": "Europe", "3": "Asia", "4": "Asia", "5": "Oceania",
                  "6": "South America", "7": "North America", "8": "North America"}
    continent = measurements.snapped_reach_id.str[0].map(continents)
    if continent.isna().any():
        raise ValueError("Unknown SWORD continent code")
    continent_medians = measurements.hydraulic_head_m.abs().groupby(continent).median()
    joint_at_15 = replayed["cost_recovery_curves"].set_index("height_threshold_m").loc[15.]
    summary = {
        "files_verified": checked, "measurement_count": len(measurements), "network_obstruction_count": len(network),
        "model_inferred_height_count": int(inferred.sum()), "saved_joint_simulation_count": n_simulations,
        "central_balance_height_m": balance, "central_all_open_recoverable_global_dci_fraction": graph.all_open_gain,
        "median_absolute_hydraulic_head_m": float(measurements.hydraulic_head_m.abs().median()),
        "continent_median_absolute_head_m": continent_medians.to_dict(),
        "gauge_facility_count": len(gauge), "gauge_acquisition_count": len(acquisitions),
        "gauge_pooled_mean_absolute_error_m": float(abs(error).mean()),
        "gauge_pooled_median_absolute_error_m": float(abs(error).median()),
        "gauge_facility_weighted_mean_absolute_error_m": float(gauge.mean_absolute_error_m.mean()),
        "joint_balance_height_quantiles_m": dict(zip(("p05", "p50", "p95"), np.quantile(manuscript_draws.balance_height_m, (.05, .5, .95)).tolist(), strict=True)),
        "joint_superfragmenter_count_below_7_6_m_quantiles": dict(zip(("p05", "p50", "p95"), np.quantile(counts[:, 0], (.05, .5, .95)).tolist(), strict=True)),
        "joint_superfragmenter_count_at_or_above_7_6_m_quantiles": dict(zip(("p05", "p50", "p95"), np.quantile(counts[:, 1], (.05, .5, .95)).tolist(), strict=True)),
        "joint_below15_share_of_below40_recovery_p50": float(joint_at_15.recovery_share_below40_p50_fraction),
        "joint_below15_share_of_below40_cost_p50": float(joint_at_15.cost_share_below40_p50_fraction),
        "runtime": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__},
        "scope": "Central model application and connectivity; replay of saved primary joint simulations. No models refitted or fresh simulations generated.",
    }
    # Write only after every comparison has passed.
    output.mkdir(parents=True)
    central.to_csv(output / "central_connectivity_and_cost.csv", index=False)
    for name, table in replayed.items():
        table.to_csv(output / f"{name}.csv", index=False)
    pd.DataFrame(permutation_rows).to_csv(output / "permutation_summary.csv", index=False)
    pd.DataFrame(validation_rows).to_csv(output / "cost_validation_metrics.csv", index=False)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(f"All checks passed. Results written to {output}")


if __name__ == "__main__":
    main()
