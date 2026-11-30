"""Coverage-only family fallback and duplicate precedence."""
from __future__ import annotations

import numpy as np
import pandas as pd
from .screening import allowed_alternative


def measurement_identity_with_precedence(summary, new_ids, rule):
    """Return removals for a fill-only family, keeping existing representatives."""
    measured = summary.dropna(subset=["median_drop_m", "drop_count"]).copy()
    measured["dl_grod_id"] = measured.dl_grod_id.astype("int64")
    baseline_representatives = measured.loc[
        ~measured.dl_grod_id.astype(int).isin(new_ids)
        & pd.to_numeric(measured.get("collapsed_into_dl_grod_id"), errors="coerce").isna()
    ].copy()
    comparison = pd.concat(
        [baseline_representatives, measured.loc[measured.dl_grod_id.astype(int).isin(new_ids)]],
        ignore_index=True,
    )
    mpairs = rule.measurement_pairs(comparison, set())
    mpairs = mpairs[
        mpairs.id1.astype(int).isin(new_ids) | mpairs.id2.astype(int).isin(new_ids)
    ].copy()
    collapsed = mpairs[mpairs.measurement_rule.ne("not_collapsed_distinct_fit")].copy()
    components: list[dict[str, object]] = []
    provenance_rows: list[dict[str, object]] = []
    if len(collapsed):
        union = rule.UnionFind()
        for row in collapsed.itertuples(index=False):
            union.union(int(row.id1), int(row.id2))
        indexed = comparison.set_index("dl_grod_id")
        for number, members in enumerate(sorted(union.components(), key=min), 1):
            existing = sorted(set(members) - new_ids)
            if existing:
                representative = rule.representative(indexed.loc[existing].reset_index(), "measurement_identity")
            else:
                representative = rule.representative(indexed.loc[members].reset_index(), "measurement_identity")
            internal = collapsed[collapsed.id1.isin(members) & collapsed.id2.isin(members)]
            rules = sorted(set(internal.measurement_rule.astype(str)))
            component_id = f"measurement_identity_obs_obs_{number:04d}"
            components.append({
                "duplicate_component_id": component_id, "duplicate_family": "measurement_identity",
                "representative_dl_grod_id": representative, "member_count": len(members),
                "member_ids": ";".join(map(str, members)), "component_rules": ";".join(rules),
            })
            for member in members:
                if member in new_ids and member != representative:
                    provenance_rows.append({
                        "dl_grod_id": member, "collapsed_into_dl_grod_id": representative,
                        "duplicate_component_id": component_id, "duplicate_family": "measurement_identity",
                        "collapse_rule": ";".join(rules), "direct_collapsed_into_dl_grod_id": representative,
                    })
    provenance = pd.DataFrame(provenance_rows, columns=[
        "dl_grod_id", "collapsed_into_dl_grod_id", "duplicate_component_id", "duplicate_family",
        "collapse_rule", "direct_collapsed_into_dl_grod_id",
    ])
    return provenance


def apply_coverage_fallback(base, frozen_small, aggregate):
    """Apply a saved alternative family only when selected coverage has fewer than three passes.

    aggregate has alternative_pass_count and alternative_median_drop_m for each ID.
    frozen_small supplies the corresponding estimator_type. No head threshold
    selects an alternative family.
    """
    amended = base.copy()
    amended['pairing_family_pre_fallback'] = amended.pairing_family
    amended['pass_count_pre_fallback'] = amended.pass_count
    amended['pairing_family_fallback'] = False
    trigger = amended.loc[
        amended.pass_count.lt(3),
        ["dl_grod_id", "preliminary_branch", "pairing_family_pre_fallback", "pass_count_pre_fallback"],
    ].merge(
        frozen_small[["dl_grod_id", "estimator_type"]],
        on="dl_grod_id", how="left", validate="one_to_one",
    ).merge(
        aggregate,
        on="dl_grod_id", how="left", validate="one_to_one",
    )
    trigger["alternative_pairing_family"] = [
        allowed_alternative(branch, estimator)
        for branch, estimator in zip(trigger.preliminary_branch, trigger.estimator_type)
    ]
    trigger["fallback_applied"] = trigger.alternative_pairing_family.ne("") & trigger.alternative_pass_count.notna()
    trigger["fallback_reason"] = np.select(
        [
            trigger.fallback_applied,
            trigger.estimator_type.astype(str).eq("lakesp_riversp_hybrid_spatial"),
            trigger.estimator_type.notna() & trigger.alternative_pairing_family.eq(""),
        ],
        [
            "applied_existing_alternative_family_per_pass",
            "flagged_spatial_hybrid_not_primary_eligible",
            "no_eligible_alternative_family_in_frozen_per_pass",
        ],
        default="no_frozen_alternative_family_per_pass_product",
    )

    applied = trigger.loc[trigger.fallback_applied].copy()
    applied_map = applied.set_index("dl_grod_id")
    mask = amended.dl_grod_id.isin(applied_map.index)
    amended.loc[mask, "pairing_family_fallback"] = True
    amended.loc[mask, "pairing_family_fallback_from"] = amended.loc[mask, "pairing_family_pre_fallback"]
    amended.loc[mask, "pairing_family_fallback_to"] = amended.loc[mask, "dl_grod_id"].map(applied_map.alternative_pairing_family)
    amended.loc[mask, "pairing_family"] = amended.loc[mask, "pairing_family_fallback_to"]
    amended.loc[mask, "estimator_family"] = amended.loc[mask, "pairing_family_fallback_to"]
    amended.loc[mask, "pass_count"] = amended.loc[mask, "dl_grod_id"].map(applied_map.alternative_pass_count).astype(int)
    amended.loc[mask, "drop_count"] = amended.loc[mask, "pass_count"]
    amended.loc[mask, "median_drop_m"] = amended.loc[mask, "dl_grod_id"].map(applied_map.alternative_median_drop_m)
    return amended, trigger
