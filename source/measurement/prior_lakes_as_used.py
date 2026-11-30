"""As-used fixed-Prior MAD helper retained for auditing the study source.

The original head-value join below can multiply distinct acquisitions when their
heads repeat. It is preserved exactly for audit, rather than used by default.
The row-preserving routine is prior_lakes.mad_one_round. To inspect the original
hybrid calculation, pass this module's mad_one_round explicitly as mad_filter to
prior_lakes.make_hybrid_passes. This archive does not revise the released data.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

def truth(value: pd.Series) -> pd.Series:
    return value.fillna(False).astype(bool)

def mad_one_round(frame: pd.DataFrame, accept_col: str) -> pd.DataFrame:
    out = frame.copy()
    valid = truth(out[accept_col])
    d = out.loc[valid, ["dl_grod_id", "drop_m"]].copy()
    d = d.loc[np.isfinite(d.drop_m)].copy()
    g = d.groupby("dl_grod_id").drop_m
    med = g.transform("median")
    cnt = g.transform("size")
    mad = (d.drop_m - med).abs().groupby(d.dl_grod_id).transform("median")
    reject = (cnt >= 5) & (mad > 0) & ((d.drop_m - med).abs() > 3 * 1.4826 * mad)
    d["mad_rejected"] = reject
    d["mad_center_m"] = med
    d["mad_m"] = mad
    d["mad_input_count"] = cnt
    out = out.merge(d[["dl_grod_id", "drop_m", "mad_rejected", "mad_center_m", "mad_m", "mad_input_count"]], on=["dl_grod_id", "drop_m"], how="left")
    out["mad_rejected"] = truth(out.mad_rejected)
    out["half_mad_accepted"] = truth(out[accept_col]) & ~out.mad_rejected
    return out
