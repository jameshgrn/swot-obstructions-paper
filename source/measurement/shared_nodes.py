"""Shared-SWORD-node representative selection and reviewed exceptions."""
from __future__ import annotations

import numpy as np
import pandas as pd

HUMAN_SURVIVOR_OVERRIDES = {41301100770024: 21903}


def normalize_type(value: object) -> str:
    token = " ".join(str(value).strip().lower().replace("_", " ").replace("-", " ").split())
    return {"dam": "Dam", "low head dam": "Low-head Dam", "lock": "Lock"}.get(token, str(value).strip())

def member_rank(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    out["_support"] = pd.to_numeric(out["drop_count"], errors="coerce").fillna(-1)
    out["_dam_tiebreak"] = out["type"].map(normalize_type).eq("Dam").astype(int)
    return out.sort_values(
        ["_support", "_dam_tiebreak", "dl_grod_id"],
        ascending=[False, False, True],
        kind="stable",
    )

def survivor(group: pd.DataFrame) -> pd.Series:
    'Rank a new shared-node group by pass support, Dam tiebreak and identifier; stop for an unreviewed factor-of-two head disagreement.'
    g = group.copy()
    heads = pd.to_numeric(g.median_drop_m, errors="coerce")
    if heads.min() > 0 and heads.max() / heads.min() > 2:
        raise RuntimeError(f"STOP: head-discordant new shared node {int(g.snapped_node_id.iloc[0])}; manual review required")
    g["_dam"] = g.normalized_type.astype(str).str.lower().eq("dam")
    return g.sort_values(["pass_count", "_dam", "dl_grod_id"], ascending=[False, False, True], kind="mergesort").iloc[0]

def collapse_shared_nodes(measurement, evidence, members):
    """Apply the supplied reviewed shared-node actions and the fixed survivor exception."""
    measurement = measurement.copy()
    evidence = evidence.copy()
    evidence["snapped_node_id"] = pd.to_numeric(evidence.snapped_node_id, errors="raise").astype("int64")
    measurement["dl_grod_id"] = pd.to_numeric(measurement.dl_grod_id, errors="raise").astype("int64")
    measurement_ids = set(measurement.dl_grod_id)
    collapse_nodes = set(evidence.loc[evidence.final_collapse_action.eq("collapse"), "snapped_node_id"].astype(int))
    reviewed_nodes = set(evidence.loc[evidence.reviewed_discordant_node.astype(str).str.lower().isin(["true", "1"]), "snapped_node_id"].astype(int))
    evidence_lookup = evidence.set_index("snapped_node_id")

    ledger_rows: list[dict[str, object]] = []
    removed_measurement_ids: set[int] = set()
    resolved_verdict_rows: list[dict[str, object]] = []

    for node, group in members.groupby("snapped_node_id_split", sort=True):
        node = int(node)
        if node not in collapse_nodes:
            continue
        group = group.copy()
        ranked_all = member_rank(group)
        survivor_basis = "predeclared_highest_support_dam_tiebreak_lowest_id"
        unit_survivor = int(ranked_all.iloc[0].dl_grod_id)
        if node in HUMAN_SURVIVOR_OVERRIDES:
            unit_survivor = int(HUMAN_SURVIVOR_OVERRIDES[node])
            survivor_basis = "reviewed_survivor_override"
        eligible = group.loc[group.dl_grod_id.isin(measurement_ids)].copy()
        if len(eligible) >= 2:
            ranked_measurement = member_rank(eligible)
            measurement_survivor = int(ranked_measurement.iloc[0].dl_grod_id)
            if node in HUMAN_SURVIVOR_OVERRIDES:
                override = int(HUMAN_SURVIVOR_OVERRIDES[node])
                if override not in set(eligible.dl_grod_id.astype(int)):
                    raise RuntimeError(f"STOP: override {override} is outside the measurement cohort at node {node}")
                measurement_survivor = override
            measurement_removed = set(eligible.dl_grod_id.astype(int)) - {measurement_survivor}
            removed_measurement_ids |= measurement_removed
        elif len(eligible) == 1:
            measurement_survivor = int(eligible.iloc[0].dl_grod_id)
            measurement_removed = set()
        else:
            measurement_survivor = None
            measurement_removed = set()

        heads = pd.to_numeric(group.median_drop_m_split, errors="raise")
        composite_max = float(heads.max())
        max_head_ids = set(group.loc[np.isclose(heads, composite_max, rtol=0, atol=1e-12), "dl_grod_id"].astype(int))
        ev = evidence_lookup.loc[node]
        removed_all = set(group.dl_grod_id.astype(int)) - {unit_survivor}

        for row in group.sort_values("dl_grod_id").itertuples(index=False):
            did = int(row.dl_grod_id)
            in_measurement = did in measurement_ids
            if not in_measurement:
                measurement_action = "outside_amendment1_measurement_cohort"
            elif did in measurement_removed:
                measurement_action = "remove_duplicate_measurement"
            elif measurement_survivor == did:
                measurement_action = "retain_measurement_representative"
            else:
                measurement_action = "retain_existing_single_measurement"
            ledger_rows.append({
                "snapped_node_id": node,
                "dl_grod_id": did,
                "type": normalize_type(row.type),
                "median_drop_m": float(row.median_drop_m_split),
                "pass_count": int(float(row.drop_count)),
                "final_node_classification": ev.final_classification,
                "unit_survivor_dl_grod_id": unit_survivor,
                "is_unit_survivor": did == unit_survivor,
                "survivor_basis": survivor_basis,
                "is_existing_network_max_head_member": did in max_head_ids,
                "existing_network_composite_head_m": composite_max,
                "in_amendment1_measurement_cohort": in_measurement,
                "measurement_survivor_dl_grod_id": "" if measurement_survivor is None else measurement_survivor,
                "measurement_action": measurement_action,
                "discordant_member_flag": node in reviewed_nodes and did in removed_all,
                "discordant_measurement_flag": node in reviewed_nodes and did in measurement_removed,
            })

    staged = measurement.loc[~measurement.dl_grod_id.isin(removed_measurement_ids)].copy()
    return staged, pd.DataFrame(ledger_rows)
