"""Training-local spline preprocessing and weighted Huber regression."""
from __future__ import annotations
import numpy as np
import pandas as pd
from sklearn.linear_model import HuberRegressor
from sklearn.preprocessing import SplineTransformer, StandardScaler
PREDICTORS = ['structural_height_m', 'riveratlas_upland_skm2', 'riveratlas_dis_m3_pyr',
              'riveratlas_road_density', 'riveratlas_flow_variability_ratio']
ALPHAS = np.logspace(-4, 2, 25)
HUBER_EPSILON = 1.35
HEIGHT_GRID_N = 256
class FixedBasis:
    def __init__(self, us_training: pd.DataFrame):
        raw = np.log1p(us_training[PREDICTORS].to_numpy(float))
        self.knots = np.quantile(raw, np.linspace(0, 1, 4), axis=0)
        self.spline = SplineTransformer(
            degree=2, knots=self.knots, extrapolation="linear", include_bias=False
        ).fit(raw)
        self.scaler = StandardScaler().fit(self.spline.transform(raw))

    def transform(self, frame: pd.DataFrame) -> np.ndarray:
        raw = np.log1p(frame[PREDICTORS].to_numpy(float))
        return self.scaler.transform(self.spline.transform(raw))

    def metadata(self) -> dict:
        return {
            "predictors": PREDICTORS,
            "raw_predictor_knots": {
                field: np.expm1(self.knots[:, index]).tolist() for index, field in enumerate(PREDICTORS)
            },
            "basis_mean": self.scaler.mean_.tolist(),
            "basis_scale": self.scaler.scale_.tolist(),
            "degree": 2,
            "n_knots": 4,
            "basis_source": "U.S. Duda training records in the current fitting partition",
        }


def fit_huber(basis: FixedBasis, training: pd.DataFrame, alpha: float, weight_field: str) -> HuberRegressor:
    model = HuberRegressor(
        epsilon=HUBER_EPSILON, alpha=float(alpha), max_iter=5000, tol=1e-7
    )
    return model.fit(
        basis.transform(training), np.log(training.cost_usd_2020.to_numpy(float)),
        sample_weight=training[weight_field].to_numpy(float),
    )


def bounded_inputs(frame: pd.DataFrame, limits: pd.DataFrame) -> pd.DataFrame:
    return frame[PREDICTORS].astype(float).clip(limits.loc["min"], limits.loc["max"], axis=1)
