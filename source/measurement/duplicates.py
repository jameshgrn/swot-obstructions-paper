"""Physical-pool and same-reach measurement duplicate rules."""
from __future__ import annotations

import math
import numpy as np
import pandas as pd


class UnionFind:
    def __init__(self) -> None:
        self.parent: dict[int, int] = {}

    def find(self, item: int) -> int:
        self.parent.setdefault(item, item)
        if self.parent[item] != item:
            self.parent[item] = self.find(self.parent[item])
        return self.parent[item]

    def union(self, left: int, right: int) -> None:
        a, b = self.find(left), self.find(right)
        if a != b:
            self.parent[b] = a

    def components(self) -> list[list[int]]:
        groups: dict[int, list[int]] = {}
        for item in self.parent:
            groups.setdefault(self.find(item), []).append(item)
        return [sorted(values) for values in groups.values() if len(values) > 1]

def split_tokens(value: object) -> list[str]:
    if pd.isna(value):
        return []
    return [
        token.strip() for token in str(value).replace("|", ";").split(";")
        if token.strip() and token.strip().lower() not in {"nan", "none", "<na>", "0", "-999", "-9999"}
    ]

def haversine_m(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    radius = 6_371_008.8
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * radius * math.asin(math.sqrt(a))

def normalize_type(value: object) -> str:
    return " ".join(str(value).strip().lower().replace("_", " ").replace("-", " ").split())

def representative(frame: pd.DataFrame, family: str) -> int:
    ranked = frame.assign(
        _facc=pd.to_numeric(frame.facc, errors="coerce").fillna(-1.0),
        _count=pd.to_numeric(frame.drop_count, errors="coerce").fillna(-1),
        _abs=pd.to_numeric(frame.median_drop_m, errors="coerce").abs().fillna(-1.0),
    )
    if family == "physical":
        ranked = ranked.sort_values(["_count", "_abs", "dl_grod_id"], ascending=[False, False, True])
    else:
        ranked = ranked.sort_values(["_facc", "_count", "_abs", "dl_grod_id"], ascending=[False, False, False, True])
    return int(ranked.iloc[0].dl_grod_id)

def component_tables(
    summary: pd.DataFrame, pairs: pd.DataFrame, family: str, rule_column: str
) -> tuple[pd.DataFrame, pd.DataFrame, set[int]]:
    uf = UnionFind()
    for row in pairs.itertuples(index=False):
        uf.union(int(row.id1), int(row.id2))
    indexed = summary.set_index("dl_grod_id")
    components, provenance, removed = [], [], set()
    for number, members in enumerate(sorted(uf.components(), key=min), 1):
        frame = indexed.loc[members].reset_index()
        rep = representative(frame, family)
        internal = pairs[pairs.id1.isin(members) & pairs.id2.isin(members)]
        rules = sorted(set(internal[rule_column].astype(str)))
        component_id = f"{family}_{number:04d}"
        components.append({
            "duplicate_component_id": component_id,
            "duplicate_family": family,
            "representative_dl_grod_id": rep,
            "member_count": len(members),
            "member_ids": ";".join(map(str, members)),
            "component_rules": ";".join(rules),
        })
        for member in members:
            if member != rep:
                removed.add(member)
                provenance.append({
                    "dl_grod_id": member,
                    "collapsed_into_dl_grod_id": rep,
                    "duplicate_component_id": component_id,
                    "duplicate_family": family,
                    "collapse_rule": ";".join(rules),
                })
    return pd.DataFrame(components), pd.DataFrame(provenance), removed

def physical_pairs(summary: pd.DataFrame, phase1: pd.DataFrame) -> pd.DataFrame:
    hybrid_ids = set(summary.loc[summary.estimator_family.eq("lakesp_prior_riversp_hybrid"), "dl_grod_id"].astype(int))
    phase1 = phase1[phase1.dl_grod_id.astype(int).isin(hybrid_ids)].copy()
    links = []
    for row in phase1.itertuples(index=False):
        did = int(row.dl_grod_id)
        for value in split_tokens(getattr(row, "selected_prior_lake_id", None)):
            links.append((did, "lake_id", value))
        for value in split_tokens(getattr(row, "obs_lake_ids_found", None)):
            links.append((did, "lake_id", value))
    links_df = pd.DataFrame(links, columns=["dl_grod_id", "unit_kind", "unit_value"]).drop_duplicates()
    by_id = summary.set_index("dl_grod_id")
    rows = []
    for (kind, value), group in links_df.groupby(["unit_kind", "unit_value"]):
        ids = sorted(set(group.dl_grod_id.astype(int)) & set(by_id.index.astype(int)))
        for i, left in enumerate(ids):
            for right in ids[i + 1:]:
                a, b = by_id.loc[left], by_id.loc[right]
                distance = haversine_m(a.dl_grod_lat, a.dl_grod_lon, b.dl_grod_lat, b.dl_grod_lon)
                if distance < 1000.0:
                    rows.append({"id1": left, "id2": right, "distance_m": distance, "unit_kind": kind, "unit_value": value, "physical_rule": "shared_fixed_pool_identity_lt1km"})
    if not rows:
        return pd.DataFrame(columns=["id1", "id2", "distance_m", "unit_kind", "unit_value", "physical_rule"])
    raw = pd.DataFrame(rows)
    return raw.sort_values(["distance_m", "id1", "id2"]).drop_duplicates(["id1", "id2"])

def measurement_pairs(summary: pd.DataFrame, excluded: set[int]) -> pd.DataFrame:
    eligible = summary[~summary.dl_grod_id.astype(int).isin(excluded)].copy()
    eligible["type_norm"] = eligible.type.map(normalize_type)
    rows = []
    for (reach, kind), group in eligible.groupby(["snapped_reach_id", "type_norm"], dropna=False):
        records = list(group.sort_values("dl_grod_id").itertuples(index=False))
        for i, left in enumerate(records):
            for right in records[i + 1:]:
                distance = haversine_m(left.dl_grod_lat, left.dl_grod_lon, right.dl_grod_lat, right.dl_grod_lon)
                if distance >= 1000.0:
                    continue
                diff = abs(float(left.median_drop_m) - float(right.median_drop_m))
                threshold = max(0.05, 0.05 * max(abs(float(left.median_drop_m)), abs(float(right.median_drop_m))))
                exact = float(left.median_drop_m) == float(right.median_drop_m) and int(left.drop_count) == int(right.drop_count)
                rule = "exact_median_and_drop_count" if exact else "fit_similarity" if diff <= threshold else "not_collapsed_distinct_fit"
                rows.append({
                    "id1": int(left.dl_grod_id), "id2": int(right.dl_grod_id),
                    "distance_m": distance, "reach_id": reach, "type_norm": kind,
                    "drop1_m": float(left.median_drop_m), "drop2_m": float(right.median_drop_m),
                    "drop_count1": int(left.drop_count), "drop_count2": int(right.drop_count),
                    "drop_abs_diff_m": diff, "fit_similarity_threshold_m": threshold,
                    "measurement_rule": rule,
                })
    return pd.DataFrame(rows, columns=[
        "id1", "id2", "distance_m", "reach_id", "type_norm", "drop1_m", "drop2_m",
        "drop_count1", "drop_count2", "drop_abs_diff_m", "fit_similarity_threshold_m",
        "measurement_rule",
    ])
