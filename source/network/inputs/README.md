# Prepared network inputs

The four NPZ archives are exact copies of the processed topology/metric inputs.
They contain numeric arrays, no Python objects, physical heights, costs, or model
fits. Open them with `numpy.load(path, allow_pickle=False)`. The CSV is a current
identity/rate projection of the inventory-uncertainty input.

| File | Role |
| --- | --- |
| `mhv_sword_extent.npz` | MHV network with physical length restricted to the connected extent spanning SWORD positions |
| `mhv_full_basins.npz` | Same obstruction cuts, with full native MHV channel length in the represented basins |
| `eu_sword_fragments.npz` | SWORD grouped connections, EU-eligible obstruction mask, and EU-clipped original-fragment weights |
| `eu_mhv_component_weights.npz` | EU-clipped original-component lengths for each of the two MHV definitions |
| `commission_population.csv` | Current retained obstruction IDs, class-specific false-positive rates, support/review flags, and sampling eligibility |

## MHV arrays

| Array | Meaning |
| --- | --- |
| `units` | Stable scientific unit ID for each local obstruction edge, 21,682 entries |
| `edge_left`, `edge_right` | Endpoint component indices for each edge in that same local order |
| `component_mass` | Physical component length in km, including zero-mass routing/accounting components |
| `component_system` | Natural river-system index for every component |
| `system_length` | System denominators in km; one is used as a harmless denominator for a zero-mass system |
| `total_length` | Sum of actual physical lengths, excluding the harmless zero-system denominators |

`mhv.load_engine(path)` returns `(engine, units)`. Select `full_height[units]`
before calling `engine.scenario` or `programs.evaluate` directly. For
`uncertainty.source_and_joint_curves`, keep the full height vectors and cost
evaluators in stable-ID order and supply `unit_ids=units`; that adapter maps
both heights and prices after full-slot cost prediction. Unit 19902 is already absent from the local
`units` mapping; index 1961 must still be open before baseline. The local graph
therefore has 21,682 cuts while the retained paid/permutation population has
21,681 obstructions. Do not filter the topology by row number.

The MHV graphs contain 208 auxiliary zero-length accounting connections for
obstructions without native MHV support. These preserve membership and paid
cost when selected while contributing zero MHV connectivity return. They do
not establish a native mapped channel at those positions.

## EU arrays

| Array | Meaning |
| --- | --- |
| `eligible` | EU-country membership by matched SWORD node, in full 21,683-slot order |
| `fragment_weights` | EU-clipped physical length of each original SWORD fragment in km |
| `edge_offsets` | Half-open offsets into endpoint arrays, one slice per stable unit; 21,684 entries |
| `edge_left`, `edge_right` | Original-fragment endpoints for all edges of each obstruction |

Pass these arrays to `eu_target.eu_cross(height, price, eligible, edge_offsets,
edge_left, edge_right, fragment_weights)`. Height and price must use full stable
unit order. Initialize missing public IDs as nonfinite heights and zero costs,
then fill from the current public network table. Permanent-open connections and
sampled false positives must be contracted before the program baseline.

The country boundary is Natural Earth 1:50-million Admin 0 countries and the
retained members are the 27 EU states listed in `eu_geometry.EU27`. Physical
length uses SWORD types 1, 3, 4 and 5. Type 6 retains routing with zero length.
Clipping uses WGS84 geodesic lengths after intersection with the country union.

`eu_mhv_component_weights.npz` supplies `footprint` and `full`, each with the
same component order as its corresponding MHV topology archive. These lengths
use the same fixed native cuts and WGS84 geodesic station intervals, clipped to
the same country union. `eu_target.load_prepared_worlds` pairs these arrays with
the appropriate graph and indexes the global EU eligibility mask by its local
`units`. No MHV geometry or remote clipping job is needed to use these weights.

## Inventory uncertainty

`commission_population.csv` has one row for each current public obstruction.
Its fields are the stable `obstruction_id`, `inventory_class`,
`independent_database_support`, `positive_existence_review`,
`false_positive_rate`, and `commission_draw_eligible`. Boolean strings use
lowercase `true` and `false`. Rates are 0.007 for dams, 0 for locks and 0.0278
for low-head dams, following He et al. (2025), cited in Data S1. The representative
inventory class is selected at obstruction-unit level. Any independent database
support or positive existence review within a grouped obstruction makes its
presence fixed. The eligibility flag is exactly
`not support and not positive review`. The actual sampled-unit list additionally
requires `rate > 0`, so uncertain locks retain zero false-positive probability.
Current permanent-open IDs
are absent from this table. `uncertainty.load_commission_population` reads and
checks that identity/rule and returns the two arrays consumed by
`commission_draws`. Per-unit stream 83 preserves the existing identity-specific
random stream even after permanent-open units are omitted.

The topology files derive from SWORD and MERIT Hydro Vector. Source references and
their retained third-party rights are described in the parent source README
and the study's Data S1 README. No old heights, currency multipliers or prices
should be obtained from any earlier source snapshot.
