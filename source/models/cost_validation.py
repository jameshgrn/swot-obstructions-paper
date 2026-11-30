"""Project separation, leakage-controlled partitions, selection and scoring."""
from __future__ import annotations
from dataclasses import dataclass
import time
import warnings
import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import r2_score
from threadpoolctl import threadpool_limits
from . import cost_basis as base
from .cost_projection import AdditiveMonotoneProjection
MONOTONE = ['structural_height_m', 'riveratlas_dis_m3_pyr']
FEATURE_COLUMNS = ['record_id', 'project_group', 'source_set', *base.PREDICTORS]
TRAIN_COLUMNS = [*FEATURE_COLUMNS, 'primary_weight', 'cost_usd_2020']
REPORT_COLUMNS = ['fit_country', 'construction_multiplier_central',
                  'market_cost_usd_2020', 'common_price_cost_usd_2020']
def group_splits(frame: pd.DataFrame, seed: int, repeats: int = 5, folds: int = 10) -> list[dict]:
    table = frame.groupby("project_group", sort=False).agg(
        project_weight=("primary_weight", "sum"), records=("record_id", "size")).reset_index()
    if len(table) < folds:
        raise RuntimeError("not enough projects for frozen fold count")
    groups = frame.project_group.astype(str).to_numpy()
    splits = []
    for repeat in range(repeats):
        work = table.copy()
        work["tie_break"] = np.random.default_rng(seed + repeat).random(len(work))
        work = work.sort_values(["project_weight", "tie_break"], ascending=[False, True])
        loads = np.zeros(folds)
        allocation = {}
        for row in work.itertuples(index=False):
            fold = int(np.argmin(loads))
            allocation[str(row.project_group)] = fold
            loads[fold] += row.project_weight
        assignments = np.array([allocation[g] for g in groups])
        for fold in range(folds):
            train, test = np.flatnonzero(assignments != fold), np.flatnonzero(assignments == fold)
            assert_disjoint(frame.iloc[train], frame.iloc[test])
            splits.append({"repeat": repeat, "fold": fold, "train": train, "test": test})
    return splits


def assert_disjoint(train: pd.DataFrame, test: pd.DataFrame) -> None:
    if set(train.record_id) & set(test.record_id) or set(train.project_group) & set(test.project_group):
        raise RuntimeError("held-out record or project overlaps fitting population")


def feature_only(frame: pd.DataFrame) -> pd.DataFrame:
    return frame[FEATURE_COLUMNS].copy()


@dataclass
class Partition:
    training: pd.DataFrame
    basis: object
    limits: pd.DataFrame

    @classmethod
    def fit(cls, frame: pd.DataFrame) -> "Partition":

        train = frame[TRAIN_COLUMNS].copy()
        us = train.loc[train.source_set.eq("U.S. Duda")]
        if len(us) == 0:
            raise RuntimeError("fitting partition has no U.S. basis population")
        basis = base.FixedBasis(us)


        limits = train[base.PREDICTORS].agg(["min", "max"])
        return cls(train, basis, limits)

    def predict_member(self, alpha: float, features: pd.DataFrame) -> tuple[np.ndarray, dict]:
        if list(features.columns) != FEATURE_COLUMNS:
            raise RuntimeError("prediction accepts feature-only frames, never held-out outcomes")
        assert_disjoint(self.training, features)
        started = time.perf_counter()
        with warnings.catch_warnings(record=True) as caught, threadpool_limits(limits=1):
            warnings.simplefilter("always", ConvergenceWarning)
            model = base.fit_huber(self.basis, self.training, alpha, "primary_weight")
            projection = AdditiveMonotoneProjection.fit(model, self.basis, self.training, MONOTONE)
        bounded = features.copy()
        bounded[base.PREDICTORS] = base.bounded_inputs(features, self.limits)
        prediction = projection.predict_log(bounded)
        if not np.isfinite(prediction).all():
            raise RuntimeError("nonfinite log prediction")
        for component in projection.components.values():
            if np.any(np.diff(component.projected) < -1e-10):
                raise RuntimeError("monotonicity guard failed")
        telemetry = {"alpha": alpha, "elapsed_seconds": time.perf_counter()-started,
                     "iterations": int(model.n_iter_), "convergence_warnings": sum(issubclass(w.category, ConvergenceWarning) for w in caught)}
        return prediction, telemetry

    def metadata(self) -> dict:
        result = self.basis.metadata()
        result["basis_source"] = "U.S. records within this fitting partition only"
        result.update(training_ids=self.training.record_id.tolist(),
                      training_projects=sorted(self.training.project_group.unique()),
                      basis_ids=self.training.loc[self.training.source_set.eq("U.S. Duda"), "record_id"].tolist(),
                      bounds=self.limits.to_dict())
        return result


def one_se_selection(losses: np.ndarray) -> tuple[list[float], pd.DataFrame]:
    if losses.shape != (25, 5) or not np.isfinite(losses).all():
        raise RuntimeError("selection requires complete 25-alpha / five-repeat losses")
    means = losses.mean(axis=1)
    se = losses.std(axis=1, ddof=1) / np.sqrt(5)
    minimum_index = int(np.argmin(means))
    limit = float(means[minimum_index] + se[minimum_index])
    selected = means <= limit
    table = pd.DataFrame({"alpha": base.ALPHAS, "mean_weighted_squared_log_error": means,
                          "se_at_alpha": se, "one_se_limit": limit,
                          "minimum_error_alpha": np.arange(25) == minimum_index,
                          "within_one_standard_error": selected})
    return list(map(float, base.ALPHAS[selected])), table


def errors(test: pd.DataFrame, logs: np.ndarray, repeat: int, fold: int) -> pd.DataFrame:

    table = test[["record_id", "project_group", "source_set", "primary_weight", *REPORT_COLUMNS]].copy()
    table["repeat"], table["fold"] = repeat, fold
    table["predicted_common_usd_2020"] = np.exp(logs)
    table["predicted_market_usd_2020"] = np.exp(logs) * table.construction_multiplier_central
    table["signed_log_error"] = logs - np.log(table.common_price_cost_usd_2020)
    table["signed_dollar_error"] = table.predicted_market_usd_2020-table.market_cost_usd_2020
    table["absolute_log_error"] = table.signed_log_error.abs()
    table["absolute_dollar_error"] = table.signed_dollar_error.abs()
    table["prediction_over_observed"] = table.predicted_market_usd_2020/table.market_cost_usd_2020
    table["error_factor"] = np.maximum(table.prediction_over_observed, 1/table.prediction_over_observed)
    table["tenfold_error"] = table.error_factor.ge(10)
    return table


def metrics(table: pd.DataFrame) -> dict:
    y, p = table.market_cost_usd_2020.to_numpy(), table.predicted_market_usd_2020.to_numpy()
    return {"records": len(table), "projects": table.project_group.nunique(),
            "r2_log": float(r2_score(np.log(y), np.log(p))) if len(y)>1 else None,
            "r2_dollar": float(r2_score(y, p)) if len(y)>1 else None,
            "mae_dollar": float(np.mean(np.abs(p-y))), "rmse_dollar": float(np.sqrt(np.mean((p-y)**2))),
            "median_absolute_dollar_error": float(np.median(np.abs(p-y))),
            "median_error_factor": float(np.median(np.maximum(p/y, y/p))),
            "tenfold_error_count": int(np.sum(np.maximum(p/y, y/p)>=10)),
            "mean_signed_log_error": float(np.mean(np.log(p/y))),
            "sum_predicted_over_sum_observed": float(p.sum()/y.sum()),
            "aggregate_dollar_deficit": float((y-p).sum()),
            "weighted_squared_common_log_error": float(np.average(table.signed_log_error**2, weights=table.primary_weight))}
