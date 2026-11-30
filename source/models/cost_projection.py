"""Monotone additive contributions for structural height and discharge."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
import pandas as pd
from sklearn.isotonic import IsotonicRegression
from . import cost_basis as base
from . import cost_basis as prior
@dataclass
class PredictorProjection:
    field: str
    feature_slice: slice
    grid: np.ndarray
    original: np.ndarray
    projected: np.ndarray
    isotonic: IsotonicRegression
    shift: float
    support_min: float
    support_max: float

    def contribution(self, values: np.ndarray) -> np.ndarray:
        bounded = np.clip(np.asarray(values, dtype=float), self.support_min, self.support_max)
        return self.isotonic.predict(bounded) + self.shift


@dataclass
class AdditiveMonotoneProjection:
    model: object
    basis: object
    components: dict[str, PredictorProjection]

    @classmethod
    def fit(cls, model, basis, training: pd.DataFrame, fields: list[str]) -> "AdditiveMonotoneProjection":
        if len(model.coef_) % len(base.PREDICTORS):
            raise RuntimeError("spline coefficient blocks do not reconcile")
        block = len(model.coef_) // len(base.PREDICTORS)
        transformed_training = basis.transform(training)
        weights = training.primary_weight.to_numpy(float)
        components: dict[str, PredictorProjection] = {}
        for field in fields:
            predictor_index = base.PREDICTORS.index(field)
            feature_slice = slice(predictor_index * block, (predictor_index + 1) * block)
            support_min = float(training[field].min())
            support_max = float(training[field].max())
            if support_min < 0 or support_max <= support_min:
                raise RuntimeError(f"invalid support for {field}")
            start = max(support_min, np.finfo(float).eps)
            grid = np.geomspace(start, support_max, prior.HEIGHT_GRID_N)
            if support_min == 0:
                grid[0] = 0.0
            reference = pd.DataFrame({
                name: np.repeat(float(training[name].median()), len(grid))
                for name in base.PREDICTORS
            })
            reference[field] = grid
            transformed_grid = basis.transform(reference)
            original = transformed_grid[:, feature_slice] @ model.coef_[feature_slice]
            isotonic = IsotonicRegression(increasing=True, out_of_bounds="clip")
            raw_projected = isotonic.fit_transform(grid, original)
            training_original = transformed_training[:, feature_slice] @ model.coef_[feature_slice]
            training_projected = isotonic.predict(training[field].to_numpy(float))
            shift = float(np.average(training_original - training_projected, weights=weights))
            components[field] = PredictorProjection(
                field=field, feature_slice=feature_slice, grid=grid, original=original,
                projected=raw_projected + shift, isotonic=isotonic, shift=shift,
                support_min=support_min, support_max=support_max,
            )
        return cls(model=model, basis=basis, components=components)

    def predict_log(self, frame: pd.DataFrame) -> np.ndarray:
        transformed = self.basis.transform(frame)
        prediction = self.model.predict(transformed)
        for field, component in self.components.items():
            original = transformed[:, component.feature_slice] @ self.model.coef_[component.feature_slice]
            prediction = prediction - original + component.contribution(frame[field].to_numpy(float))
        return prediction

    def nonheight_log(self, frame: pd.DataFrame) -> np.ndarray:
        transformed = self.basis.transform(frame)
        prediction = self.model.predict(transformed)
        component = self.components["structural_height_m"]
        original = transformed[:, component.feature_slice] @ self.model.coef_[component.feature_slice]
        return prediction - original
