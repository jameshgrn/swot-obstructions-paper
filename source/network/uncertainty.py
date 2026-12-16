"""Physical uncertainty streams and paired source/joint orchestration.

The source functions require explicit retained-pass, facility, model, residual,
inventory, and graph inputs. They do not generate any draws at import time.
"""
from __future__ import annotations
from typing import Protocol
from types import SimpleNamespace
import csv
import numpy as np
from ..models import height_uncertainty as exact
from .programs import evaluate, curve_cost

MASTER_SEED = 20260905
EXCLUDED = [1961, 19902, 20381]
FULL_SLOT_COUNT = 21683
NAMES = ["measurement", "height_fit", "height_predictive", "inventory", "cost", "joint"]


class Population(Protocol):
    commission_units: np.ndarray
    commission_rates: np.ndarray

def load_commission_population(path):
    """Load the disclosed current unit/rate projection in stable unit order."""
    with open(path, newline="") as stream:
        rows = list(csv.DictReader(stream))
    ids = np.array([int(row["obstruction_id"]) for row in rows], dtype=np.int64)
    rates = np.array([float(row["false_positive_rate"]) for row in rows])
    support = np.array([row["independent_database_support"] == "true" for row in rows])
    reviewed = np.array([row["positive_existence_review"] == "true" for row in rows])
    eligible = np.array([row["commission_draw_eligible"] == "true" for row in rows])
    np.testing.assert_array_equal(eligible, ~support & ~reviewed)
    if len(np.unique(ids)) != len(ids) or np.isin(ids, EXCLUDED).any():
        raise ValueError("Commission table must contain unique retained stable IDs")
    sampled = eligible & (rates > 0)
    return SimpleNamespace(commission_units=ids[sampled], commission_rates=rates[sampled])

def bootstrap_median_draws(
    pass_values: dict[int, np.ndarray],
    obstruction_ids: np.ndarray,
    draws: int,
    stream: int,
) -> np.ndarray:
    output = np.empty((draws, len(obstruction_ids)), dtype=np.float64)
    for column, obstruction_id in enumerate(obstruction_ids):
        values = np.sort(pass_values[int(obstruction_id)])
        n = len(values)
        rng = np.random.default_rng(
            np.random.SeedSequence([MASTER_SEED, stream, int(obstruction_id)])
        )
        if n % 2:
            order = n // 2 + 1
            uniform = rng.beta(order, n + 1 - order, size=draws)
            index = np.minimum((uniform * n).astype(int), n - 1)
            output[:, column] = values[index]
        else:
            lower_order = n // 2
            lower = rng.beta(lower_order, n + 1 - lower_order, size=draws)
            spacing = rng.beta(1, n - lower_order, size=draws)
            upper = lower + (1.0 - lower) * spacing
            lower_index = np.minimum((lower * n).astype(int), n - 1)
            upper_index = np.minimum((upper * n).astype(int), n - 1)
            output[:, column] = 0.5 * (values[lower_index] + values[upper_index])
    return output

def commission_draws(population: Population, draws: int, stream: int) -> np.ndarray:
    removed = np.empty((draws, len(population.commission_units)), dtype=bool)
    for column, (unit, rate) in enumerate(
        zip(population.commission_units, population.commission_rates)
    ):
        rng = np.random.default_rng(
            np.random.SeedSequence([MASTER_SEED, stream, int(unit)])
        )
        removed[:, column] = rng.random(draws) < rate
    return removed

def scenario_heights(st: dict, draw: int, saved: dict) -> dict[str, np.ndarray]:
    known = st["known"]
    sampled = st["head_draws"][draw]
    base = st["head"]
    uniform = np.random.default_rng(np.random.SeedSequence([exact.SEED, 200, draw])).random(len(base))
    counts = {}
    residual = {}
    for variant in exact.VARIANTS:
        pack = st["packs"][variant]
        counts[variant] = exact.bootstrap_counts(pack, draw)
        for label, query in (("sampled", sampled), ("central", base)):
            if label == "central" and variant != "pooled":
                continue
            residual[(variant, label)] = exact.selected_residual(
                pack, st["exact_packs"][variant], query, uniform, counts[variant])

    def build(variant: str, query: np.ndarray, beta, res) -> np.ndarray:
        h = st["fixed_height"].copy()
        if res is None:
            h[~known] = exact.height(st["packs"][variant], query, beta, np.zeros(len(query)))
        else:
            h[~known] = exact.height(st["packs"][variant], query, beta, res)
        return h

    center = build("pooled", base, None, None)
    result = {
        "measurement": build("pooled", sampled, None, None),
        "height_fit": build("pooled", base, np.asarray(saved["pooled"]), None),
        "height_predictive": build("pooled", base, None, residual[("pooled", "central")]),
        "inventory": center.copy(),
        "cost": center.copy(),
        "joint": build("pooled", sampled, np.asarray(saved["pooled"]), residual[("pooled", "sampled")]),
        "joint_without_head_sampling": build("pooled", base, np.asarray(saved["pooled"]), residual[("pooled", "central")]),
        "joint_equal_source": build("equal_source", sampled, np.asarray(saved["equal_source"]), residual[("equal_source", "sampled")]),
        "joint_without_wisconsin": build("without_wisconsin", sampled, np.asarray(saved["without_wisconsin"]), residual[("without_wisconsin", "sampled")]),
    }
    excluded = st["population"].commission_units[st["commission"][draw]]
    for name in ["inventory", "joint", "joint_without_head_sampling",
                 "joint_equal_source", "joint_without_wisconsin"]:
        result[name][excluded] = np.nan
    return result

def source_and_joint_curves(engine, source_heights, central_height, joint_height,
                            central_cost, bootstrap_cost, *, unit_ids=None):
    """Evaluate one paired draw without refitting or resampling.

    All six height vectors have FULL_SLOT_COUNT entries in stable unit-ID order;
    source_heights contains the four NAMES[:4] experiments. Both cost evaluators
    accept that same full-slot order and return full-slot prices. The bootstrap
    evaluator represents this draw's whole-project fit.

    unit_ids maps each engine-local position to its stable unit ID. Supply the
    units returned by mhv.load_engine for either MHV graph. Omitting it selects
    identity order and is allowed only for a full-slot engine. Do not pre-index
    height vectors or configure the evaluators with local target rows.

    Permanent opens are masked globally before cost prediction; height and price
    are then mapped together into the graph. Return connectivity through 60 m
    and costs through 40 m, using the same physical height for both operations.
    """
    if len(source_heights) != 4:
        raise ValueError("Four physical source experiments are required")
    full_heights = [np.asarray(raw, dtype=float)
                    for raw in (*source_heights, central_height, joint_height)]
    if any(raw.ndim != 1 or len(raw) != FULL_SLOT_COUNT for raw in full_heights):
        raise ValueError(f"Every height vector must have {FULL_SLOT_COUNT} stable-ID slots; do not supply engine-local arrays")
    local_count = len(engine.unit_members)
    if unit_ids is None:
        if local_count != FULL_SLOT_COUNT:
            raise ValueError("An engine-local graph requires an explicit unit_ids mapping")
        unit_ids = np.arange(FULL_SLOT_COUNT, dtype=np.int64)
    else:
        unit_ids = np.asarray(unit_ids)
        if unit_ids.ndim != 1 or len(unit_ids) != local_count or unit_ids.dtype.kind not in "iu":
            raise ValueError("unit_ids must be a one-dimensional integer mapping with one entry per engine unit")
        if ((unit_ids < 0).any() or (unit_ids >= FULL_SLOT_COUNT).any()
                or len(np.unique(unit_ids)) != len(unit_ids)):
            raise ValueError("unit_ids must contain unique stable IDs within the full-slot range")
    connectivity = []
    costs = []
    for i, raw in enumerate(full_heights):
        height = raw.copy()
        height[EXCLUDED] = np.nan
        price = central_cost.predict(height) if i < 4 else bootstrap_cost.predict(height)
        price = np.asarray(price)
        if price.ndim != 1 or len(price) != FULL_SLOT_COUNT:
            raise ValueError(f"Cost evaluators must return {FULL_SLOT_COUNT} prices in stable-ID order")
        local_height, local_price = height[unit_ids], price[unit_ids]
        physical, balance_height, scenario = evaluate(engine, local_height)
        cost, count = curve_cost(local_height, local_price)
        connectivity.append(physical)
        costs.append(cost[:, :401])
    return np.asarray(connectivity), np.asarray(costs)
