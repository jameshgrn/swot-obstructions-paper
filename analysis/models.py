"""Apply the fitted structural-height and removal-cost models.

Parameters are plain JSON. These routines apply saved fits; they do not refit
models or construct prediction intervals.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import BSpline


def structural_height(head_m, model):
    """Predict physical height from positive hydraulic head, with support clamping."""
    head = np.asarray(head_m, dtype=float)
    if head.ndim != 1 or not np.isfinite(head).all() or (head <= 0).any():
        raise ValueError("Hydraulic heads must be a finite, positive vector")
    knots, beta = np.asarray(model["knots"]), np.asarray(model["beta"])
    x = np.clip(np.log(head), knots[0], knots[-1])
    basis = np.column_stack([
        np.ones(len(x)),
        np.clip((x[:, None] - knots[:-1]) / np.diff(knots), 0, 1),
    ])
    return np.exp(basis @ beta)


def spline_features(values, basis):
    """Quadratic B-splines, linear end extrapolation, then standardization."""
    raw = np.log1p(values)
    blocks = []
    for column, spec in enumerate(basis["splines"]):
        t, degree = np.asarray(spec["knots"]), spec["degree"]
        spline = BSpline(t, np.asarray(spec["coefficients"]), degree, extrapolate=False)
        x = raw[:, column]
        bounded = np.clip(x, t[degree], t[-degree - 1])
        block = spline(bounded)
        block += (x - bounded)[:, None] * spline.derivative()(bounded)
        # The final basis function is omitted for each predictor.
        blocks.append(block[:, :-1])
    return (np.column_stack(blocks) - basis["mean"]) / basis["scale"]


def removal_cost(features, model, construction_multiplier=1.0):
    """Predict 2020 market USD, applying the country multiplier exactly once.

    features has five columns in model['predictors'] order. Physical heights
    remain unchanged for removal eligibility; bounds apply only inside prediction.
    """
    values = np.asarray(features, dtype=float)
    if values.ndim != 2 or values.shape[1] != len(model["predictors"]):
        raise ValueError("Expected one column per cost predictor")
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Cost predictors must be finite and nonnegative")
    values = np.clip(values, model["minimum"], model["maximum"])
    x = spline_features(values, model["basis"])
    members = []
    for member in model["members"]:
        coef = np.asarray(member["coefficients"])
        log_prediction = x @ coef + member["intercept"]
        for component in member["monotone_components"]:
            section = slice(component["start"], component["stop"])
            log_prediction -= x[:, section] @ coef[section]
            projected = np.interp(
                values[:, component["predictor_index"]],
                component["x"], component["y"],
            )
            log_prediction += projected + component["shift"]
        members.append(log_prediction)
    multiplier = np.asarray(construction_multiplier, dtype=float)
    if not np.isfinite(multiplier).all() or (multiplier <= 0).any():
        raise ValueError("Construction multipliers must be finite and positive")
    return np.exp(np.mean(members, axis=0)) * multiplier
