# Hydraulic-head measurement source

These files disclose the core algorithms used to prepare the study's SWOT
hydraulic-head measurements, retained-pass uncertainty and gauge comparisons.
They accept supplied tables or database paths. Importing them does not download
observations, run an extraction, fit a model or write scientific results.
The companion repository's `reproduce.py` continues to start from released
processed inputs. This source archive is separate from that small executable
workflow.

| File | Method |
| --- | --- |
| `geometry.py` | Inventory-to-SWORD snapping, main-route and river-pool support, and boundary versus mid-reach geometry |
| `tailwater_routes.py` | Downstream main-route support beyond the immediate corridor |
| `river_profiles.py` | RiverSP quality masks, nearest retained nodes, signed subtraction, same-family geometry recovery, Prior recovery and RiverSP-up/Observed-down SQL |
| `screening.py` | Symmetric single-node support, finite-slope checks, one-round MAD, source-rung selection and record gates |
| `prior_lakes.py` | The study's HALF wrapper and fixed-Prior hybrid acceptance |
| `prior_lakes_as_used.py` | Exact as-used MAD helper retained explicitly for source audit |
| `hybrid_tailwater.py` | Downstream fitted-support primitives and fixed-Prior/RiverSP time pairing |
| `observed_pairs.py` | Direction-verified, same-acquisition LakeSP Observed pairs |
| `observed_geometry.py` | Native Observed polygons to boundary-projection and upstream/downstream corridor labels |
| `family_precedence.py` | Coverage-triggered alternative-family selection and retention of existing duplicate representatives |
| `duplicates.py` | Shared-pool and same-reach measurement duplicate rules |
| `shared_nodes.py` | Later same-SWORD-node representative selection and the reviewed survivor exception |
| `reviewed_measurements.py` | Crossing-supported re-extraction, fixed reviewed node pairs and area-weighted coherent-pool replacement |
| `head_resampling.py` | Exact retained-pass resampling of each median using independent obstruction random streams |
| `gauge_validation.py` | Timestamp matching, acquisition/facility errors and fixed estimator-weight comparison |

The Python functions and SQL expressions were selected from the source used for
the measurements. Packaging removes command-line orchestration, private input
locations, plotting and diagnostic file writes. Some orchestration blocks are
now functions with explicit table arguments. The numerical masks, thresholds,
selection rules, interpolation, resampling and seeds are retained. The default
MAD row attachment and empty-result interfaces are corrected as described below.
Original
intermediate field names are kept to make the algorithms traceable. The released
Data S1 dictionaries define the public field names.

## Observation and geometry inputs

Extraction requires the cited SWOT RiverSP and LakeSP Collection D observations,
SWORD v17c topology/geometry, the obstruction inventory associations, and the
fixed Prior-waterbody and direction-verified Observed-feature associations.
These source tables and complete acquisition banks are not copied into this
directory. The input is the retained product row, with its identity, quality
flags, timestamp and routed position. `geometry.py` accepts the local SWORD
DuckDB schema with `reaches`, `nodes` and `reach_geometries`. Its geometry query
uses spatial SQL functions. Inventory and node identifiers must retain their
exact values when preparing these inputs.

The fixed 317-row river-pool identity table is supplied as
`river_pool_identities.csv`. It contains only `dl_grod_id` and `lake_reach_id`,
both identifiers. Pass its path to
`apply_frozen_pool_identity_current_geometry`; no earlier head values are used.
The function verifies adjacency in the supplied current SWORD topology, with
lake-context hybrid routing taking precedence.

`river_profiles.river_passes(observations, geometry)` expects the product fields
named in `RIVER_PASSES_SQL`, including raw/smoothed WSE, their quality flags,
ice, source granule, node/reach IDs and signed route distance. It returns all
four RiverSP masks. Apply `screening.policy_b_keep` to those rows before selecting
the rung. A missing fitted slope on a one-node side is accepted symmetrically.
For a side with multiple nodes, the finite upstream slope must be at most
0.1 m/m and the finite downstream slope at least -0.1 m/m.

The masks are R1 (`core_smooth`), R2 (`raw_recovery`), R3 (`legacy`) and R4
(`dark_water`). R3 uses raw WSE and the legacy quality screen defined in
`RIVER_PASSES_SQL`. `choose_selected_rungs` allows R3 when the selected R1/R2
median is below 0.1 m, with at least three retained passes in both that rung and
R3. No accepted measurement in the released reporting cohort uses the `legacy`
tier. Its presence in the source preserves the original fallback logic.

`tailwater_routes.long_tailwater_support` follows the mapped downstream main
route beyond the immediate 2.5 km corridor, with defaults of
32,890.06432765915 m and 96 reach traversals. These are the retained search
limits, not a distance chosen by the observed head. This extended support can
inform provisional network estimates; it does not make them accepted SWOT
measurements. The public `measurement_status` field distinguishes those groups.

The other SQL constants can be evaluated with `query_frames(sql, **frames)`.
Their required relations are explicit in the SQL:

| SQL expression | Relations |
| --- | --- |
| `GEOMETRY_RECOVERY_SQL` | `obs`, `geometry`, `gf_ids` containing `dl_grod_id` |
| `HYBRID_GEOMETRY_RECOVERY_SQL` | `obs`, `geometry`, `hybrid_meta` containing `dl_grod_id`/`lake_rung`, `hybrid_passes` |
| `RIVER_UP_OBS_DOWN_SQL` | `obs`, `geometry`, `row7_ids` containing `dl_grod_id`, `lake_down` |
| `PRIOR_QUALITY_RECOVERY_SQL` | `h1_passes` with `half_mad_accepted`, `hybrid_passes` |

For the mixed RiverSP-up/Observed-down path, eligibility requires upstream
mainstem `lakeflag = 0`. The `lake_down` relation contains the nearest
direction-verified downstream Observed feature per obstruction/cycle/pass after
quality/ice screening. Its columns are `dl_grod_id`, `cycle`, `pass`,
`source_path`, `obs_id`, `lake_downstream_wse_m`,
`lake_downstream_distance_m` and `lake_t_start`. A feature assigned to the
upstream pool must not also supply this downstream side.

Those two Observed direction fields are derived quantities.
`observed_geometry.point_buffer_intersects` implements the local AEQD 5 km
polygon match. `feature_boundaries` finds the closest source-polygon boundary
point to the inventory coordinate. `boundary_projection` creates
`boundary_upstream_projection_m` using that point and the matched SWORD reach's
upstream-minus-downstream endpoint vector, including repeat-ordinal identity
matching and an explicit unavailable-direction state. Endpoint coordinates
come from the SWORD nodes identified by `reaches.up_node_id` and
`reaches.dn_node_id`. Its `vectors` argument uses `up_x`, `up_y`, `dn_x`, `dn_y`,
`dl_grod_id` and `leverd_annex`.

`simplified_feature_geometry` prepares the same source-polygon derivative for
`corridor_direction`, which traverses upstream/downstream branches with the
20 km/500-hop limits and classifies polygon distances at 300, 500 and 1,000 m
in local AEQD coordinates. The 500 m label supplies `corridor_side_500m`.
`join_direction_labels` combines it with the boundary projection using the
original source-feature occurrence order. Native feature input tables contain
`source_path`, `obs_id` and geometry WKB; matched rows also contain obstruction
ID, `leverd_annex`, inventory coordinates and source identity. These geometry
steps do not use WSE to determine direction. The full raw polygons and SWORD
geometry are external observations, not hidden direction masks.

The inherited normal-snap corridor routine includes the entire snapped reach in
both unions, so features confined to that reach can be labeled `spans_both`.
That corridor behavior is unchanged.

The family sequence is RiverSP profile, fixed-Prior/RiverSP hybrid, river pool,
eligible saved alternative family, Observed/Observed, then guarded
RiverSP-up/Observed-down. Recovery fills unavailable coverage and does not replace
an already measured record because of its head value. Previously retained
duplicate representatives take precedence over new fill-only records.

Same-SWORD-node decisions are supplied in `shared_node_actions.csv`, covering
263 reviewed nodes. `shared_nodes.collapse_shared_nodes` retains the record with
the most usable passes, prefers a Dam when support is tied, and then chooses the
lowest DL-GROD ID. Its one reviewed exception retains DL-GROD 21903 at node
41301100770024. The action table includes the four initially ambiguous nodes
that remain uncollapsed at this stage. `later_shared_node_actions.csv` supplies
the additional decisions for newly admitted measurements, and `survivor`
contains their ranking rule. The eventual reporting cohort also requires that
a retained measurement supplies the selected network head; Data S1's
`network_obstructions.csv` and `measurements.csv` expose that final linkage.
For `collapse_shared_nodes`, membership rows use `snapped_node_id_split`,
`dl_grod_id`, `drop_count`, `type` and `median_drop_m_split`; the measurement
frame supplies eligible `dl_grod_id` values. The action CSV is its evidence
argument. Read `reviewed_discordant_node` as a Boolean flag.

Heads retain upstream-minus-downstream sign. Finite pass differences with
absolute value at most 1,000 m enter a single temporal MAD screen. When at least
five passes are available and MAD is positive, retain differences within
`3 * 1.4826 * MAD` of the median. Otherwise retain them all. Negative pass values
are not censored. Obstruction medians, pass counts, spatial support, subsequent
review decisions and duplicate resolution determine final measurement
eligibility. The released measurement table supplies that final selection.

The generic `screening.mad` helper computes each group's statistics by row
position, preserving the original row order and index labels, including duplicate
labels. This helper is separate from the Prior-lake filter below.

## HALF dependency

`prior_lakes.run_half_filter(frame, half)` accepts the imported HALF module as
its second argument. Use Wang and Trudel's
[HALF v1.0 archived release](https://doi.org/10.5281/zenodo.20782248), specifically
[`scripts/half_v1_functions.py` at v1.0](https://github.com/LARIC-jw/HALF/blob/v1.0/scripts/half_v1_functions.py).
Its SHA-256 is
`298af1bd666f6f0e70a968fd5d0dc61186161bd9f51b54461b9dc594f936fbfb`.
HALF is an external dependency under its
[MIT license](https://github.com/LARIC-jw/HALF/blob/v1.0/LICENSE).

The wrapper tries the strict, lenient and Tukey settings in order, on a fixed
Prior identity. Duplicate exact timestamps are evaluated once. Retained WSE
remains the source WSE, with no optional cross-pass elevation adjustment.
`hybrid_tailwater.pair_prior_tailwater` pairs the source Prior elevation with
accepted downstream RiverSP support within one hour. The `make_hybrid_passes`
function combines these fixed-identity and source-quality decisions with the
one-round temporal screen.

The default `prior_lakes.mad_one_round` preserves every original acquisition,
including repeated heads and duplicate input index labels. It attaches the
one-round statistics by row position. The diagnostic columns `mad_center_m`,
`mad_m` and `mad_input_count` are missing on rows outside the accepted, finite
input to this screen. The exact as-used head-value join is
preserved in `prior_lakes_as_used.mad_one_round`, because repeated heads could
multiply rows in that original helper. For an explicit audit of the original
hybrid calculation, pass that helper to
`make_hybrid_passes(fresh, hybrid, mad_filter=prior_lakes_as_used.mad_one_round)`.
The supplied processed data include this correction. Calling this helper alone
does not regenerate the dependent models or network results. See the
[Data S1 processing note](../../data/Data_S1/README.md#processing-version).

## Reviewed local replacements

Three small tables make the study-specific choices explicit:

| Table | Contents |
| --- | --- |
| `reviewed_river_pairs.csv` | The 26 reviewed DL-GROD IDs and their fixed upstream/downstream SWORD node IDs |
| `reviewed_pool_acquisitions.csv` | The six selected Prior acquisitions at two sites, fixed downstream elevations and approved Observed feature IDs |
| `reviewed_pool_components.csv` | Source-native Observed WSE, WSE uncertainty, WSE spread, area and quality for those selected components |

Read every identifier as text. WSE, `wse_u`, `wse_std` and `downstream_wse_m` are
in meters; `area_total` is in square kilometers and `quality_f` is a product
category. The acquisition granule is the complete SWOT producer identifier.
`reviewed_observed_ids` is a semicolon-separated list, not a numeric field.

For fixed-pair replacements, `fixed_pair_heads` retains an accepted original
bracket unchanged and uses only the listed reviewed node pair for the eligible
same-side cases. It does not search farther when a listed node fails quality.
Complete series are screened again with the same temporal rule. For pool
replacement, `coherent_pool_wse` computes the area-weighted mean of the listed
source components. Subtract the supplied unchanged downstream elevation. These
are the reviewed local selections, not a global phase-correction procedure.
The original complete pass series and source-quality rows remain necessary to
reconstruct each final obstruction median; their absence here is not an
unspecified selection parameter.

## Uncertainty and validation inputs

`bootstrap_median_draws` accepts a dictionary from obstruction ID to retained
signed pass values, the ordered IDs, draw count and stream number. It is the
exact ordinary bootstrap distribution of each median, evaluated using order
statistics. The master seed is 20260905. Measurement reporting uses stream 91;
the structural-height joint workflow uses stream 81. Use the same draw ordering
across dependent summaries. Negative median draws remain signed at this stage.
For nonnegative summed-head reporting they are subsequently clipped at zero,
without a new 0.1 m acquisition cutoff or redraw-based cohort selection.

`holdout_rescore` accepts candidate passes, a facility split and official matched
comparison records. Candidate passes must include
`observation_time_seconds_since_2000`, which may contain missing values.
The alternate `t_start` column is optional. It backfills a missing numeric SWOT
timestamp from the same row's `t_start`, then matches the nearest reference
within one hour. Rows without a valid timestamp in either field are excluded.
The other gauge functions accept `facility_key`, `horizontal_head_m`,
`profile_head_m` and `official_head_m`. Estimator comparisons use common support;
the reported horizontal comparison also retains acquisitions lacking a valid
profile estimate. Data S1 provides the reviewed gauge acquisitions and facility
summaries.

If a gauge configuration has no time-matched references, `holdout_rescore`
returns zero facilities/acquisitions and missing error estimates for it. Its
empty acquisition result retains the matched-table columns.

`validation_statistic_bootstrap` resamples whole facilities while retaining all
their acquisitions, with 20,000 replicates and seed 20260908. It reports the
2.5th and 97.5th percentile endpoints for pooled mean and median absolute error.
`clustered_bootstrap` uses the same replicate count/seed and the eleven weights
in `WEIGHTS` for the paired estimator-difference comparison. Its acquisition
view pools all observations in the sampled facility clusters. Its
facility-median view gives the sampled facilities equal weight. These routines
describe uncertainty in validation statistics, not a global measurement-error
distribution.

The lightweight primitives use NumPy and pandas. Geometry/SQL also uses DuckDB,
SciPy and Shapely. Observed corridor geometry also uses pyproj. Fitted downstream
support uses statsmodels. HALF's own
dependencies are described in its release, including SciPy, statsmodels,
Matplotlib and joblib. These optional source dependencies are separate from the
three-package environment used by `reproduce.py`. No full extraction,
acquisition retrieval or new scientific simulation is run by this archive.
