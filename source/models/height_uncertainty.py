"""Facility bootstrap and the continuous-head empirical residual law."""
from __future__ import annotations
import numpy as np
from scipy.optimize import lsq_linear
try:
    from numba import njit, prange
except ImportError:
    from functools import wraps
    def njit(*args, **kwargs):
        def require_numba(function):
            @wraps(function)
            def unavailable(*values, **options):
                raise ImportError('This uncertainty kernel requires Numba in a compatible numerical runtime')
            return unavailable
        return require_numba
    def prange(*args):
        raise ImportError('This uncertainty kernel requires Numba in a compatible numerical runtime')
from .height_basis import design
SEED = 20260913
BW = 0.35
VARIANTS = ['pooled', 'equal_source', 'without_wisconsin']
@njit(parallel=True, fastmath=False, cache=False)
def exact_inverse_indices(log_row_head, row_base_weight, row_facility, row_source,
                          nsource, log_query, uniform, counts, equal_source):
    """Literal left-continuous weighted ECDF at each actual log-head query."""
    out = np.empty(len(log_query), np.int64)
    b2 = BW * BW
    for j in prange(len(log_query)):
        if equal_source:
            totals = np.zeros(nsource, np.float64)
            for i in range(len(log_row_head)):
                delta = log_row_head[i] - log_query[j]
                weight = (np.exp(-.5 * delta * delta / b2) * row_base_weight[i] *
                          counts[row_facility[i]])
                totals[row_source[i]] += weight
            target = uniform[j] * nsource
            cumulative = 0.
            selected = len(log_row_head) - 1
            for i in range(len(log_row_head)):
                delta = log_row_head[i] - log_query[j]
                weight = (np.exp(-.5 * delta * delta / b2) * row_base_weight[i] *
                          counts[row_facility[i]] / totals[row_source[i]])
                cumulative += weight
                if cumulative >= target:
                    selected = i
                    break
            out[j] = selected
        else:
            total = 0.
            for i in range(len(log_row_head)):
                delta = log_row_head[i] - log_query[j]
                total += (np.exp(-.5 * delta * delta / b2) * row_base_weight[i] *
                          counts[row_facility[i]])
            target = uniform[j] * total
            cumulative = 0.
            selected = len(log_row_head) - 1
            for i in range(len(log_row_head)):
                delta = log_row_head[i] - log_query[j]
                cumulative += (np.exp(-.5 * delta * delta / b2) * row_base_weight[i] *
                               counts[row_facility[i]])
                if cumulative >= target:
                    selected = i
                    break
            out[j] = selected
    return out


def bootstrap_counts(pack: dict, draw: int) -> np.ndarray:
    rng = np.random.default_rng(np.random.SeedSequence([SEED, 100 + pack["variant_index"], draw]))
    return np.bincount(rng.integers(pack["nfac"], size=pack["nfac"]), minlength=pack["nfac"])


def selected_residual(pack: dict, exact: dict, head: np.ndarray, uniform: np.ndarray,
                      counts: np.ndarray) -> np.ndarray:
    knots = np.asarray(pack["model"]["knots"], float)
    query = np.clip(head, *np.exp(knots[[0, -1]]))
    selected = exact_inverse_indices(exact["log_row_head"], exact["row_base_weight"],
                                     exact["row_facility"], exact["row_source"],
                                     exact["nsource"], np.log(query), uniform, counts,
                                     exact["variant"] == "equal_source")
    return exact["residual"][selected]


def height(pack: dict, head: np.ndarray, beta: np.ndarray | None, residual: np.ndarray) -> np.ndarray:
    knots = np.asarray(pack["model"]["knots"], float)
    query = np.clip(head, *np.exp(knots[[0, -1]]))
    coefficient = np.asarray(pack["model"]["beta"] if beta is None else beta)
    return np.exp(design(np.log(query), knots) @ coefficient + residual)


def beta_draw(pack,draw):
    rng=np.random.default_rng(np.random.SeedSequence([SEED,100+pack['variant_index'],draw]))
    counts=np.bincount(rng.integers(pack['nfac'],size=pack['nfac']),minlength=pack['nfac'])
    w=pack['weight']*counts[pack['facidx']];sw=np.sqrt(w)
    k=pack['model']['param'][0]
    fit=lsq_linear(np.vstack([pack['x']*sw[:,None],pack['pen']]),np.r_[pack['y']*sw,np.zeros(k-1)],bounds=(np.r_[-np.inf,np.zeros(k)],np.full(k+1,np.inf)),tol=1e-9)
    assert fit.success
    return fit.x,counts
