"""Fixed-height within-system structural-height permutations.

These routines condition on the central physical heights and network, not the
uncertainty distributions. No permutation is generated at import time.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from .programs import balance

def shuffled(height, groups, seed):
    rng = np.random.default_rng(seed)
    result = height.copy()
    for group in groups:
        if len(group) > 1:
            result[group] = rng.permutation(height[group])
    return result

def within_system_groups(engine, height):
    """Indices of finite retained obstructions in each engine's natural system."""
    sid = np.array([engine.component_system[engine.edge_left[member[0]]]
                    for member in engine.unit_members])
    groups = [np.flatnonzero((sid == s) & np.isfinite(height))
              for s in np.unique(sid)]
    return [group for group in groups if len(group)]


def permutation_results(worlds, height, seeds=range(5000)):
    """Return balance heights with the same seed used separately in each world.

    Each world is a dict with world, engine, ids, and groups. ids indexes the
    full height vector; groups contains local indices from within_system_groups.
    The caller must represent permanent-open slots by nonfinite heights.
    """
    rows = []
    for seed in seeds:
        for world in worlds:
            h = height[world["ids"]]
            permuted = shuffled(h, world["groups"], seed)
            scenario = world["engine"].scenario(permuted)
            rows.append(dict(world=world["world"], permutation=seed,
                             balance_m=balance(scenario)))
    return pd.DataFrame(rows)
