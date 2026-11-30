"""Exact retained-pass bootstrap medians using independent obstruction streams."""
from __future__ import annotations

import numpy as np

MASTER_SEED = 20260905
REPORTING_STREAM = 91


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
