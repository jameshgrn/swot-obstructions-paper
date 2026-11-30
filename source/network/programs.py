"""Threshold-program evaluation, exact balance-height refinement, and costs."""
from __future__ import annotations
import numpy as np

GRID = np.round(np.arange(0, 60.01, .1), 6)

def balance(s):
    grid = GRID
    if s.heads.max() > grid[-1]:
        grid = np.round(np.arange(0, max(60., np.ceil(s.heads.max())) + .01, .1), 6)
    at = np.searchsorted(s.heads, grid, side="left")
    delta = np.r_[0., s.low_gain_after][at] - np.r_[s.high_gain_from, 0.][at]
    changes = np.flatnonzero(np.signbit(delta[:-1]) != np.signbit(delta[1:]))
    assert len(changes) == 1
    fine = np.round(grid[changes[0]] + np.arange(101) * .001, 6)
    at = np.searchsorted(s.heads, fine, side="left")
    d = np.r_[0., s.low_gain_after][at] - np.r_[s.high_gain_from, 0.][at]
    return float(fine[np.argmin(abs(d))])

def evaluate(engine, h):
    s = engine.scenario(h)
    at = np.searchsorted(s.heads, GRID, side="left")
    low = np.r_[0., s.low_gain_after][at]
    high = np.r_[s.high_gain_from, 0.][at]
    count = np.searchsorted(np.sort(h[np.isfinite(h)]), GRID, side="left")
    v = np.vstack([100 * low / s.all_open_gain, 100 * high / s.all_open_gain,
                   count, np.isfinite(h).sum() - count,
                   100 * (s.all_open_gain - low - high) / s.all_open_gain])
    np.testing.assert_allclose(v[0] + v[1] + v[4], 100., rtol=0, atol=2e-10)
    return v, balance(s), s

def curve_cost(h, p):
    valid = np.isfinite(h)
    order = np.flatnonzero(valid)[np.argsort(h[valid], kind="stable")]
    cuts = np.searchsorted(h[order], GRID, side="left")
    cumulative = np.r_[0., np.cumsum(p[order])]
    return np.stack([cumulative[cuts], cumulative[-1] - cumulative[cuts]]), cuts
