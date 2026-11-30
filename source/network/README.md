# Network and uncertainty source

These modules disclose the numerical procedures behind the network results.
The main companion command remains `python reproduce.py`. This folder is a
scientific source archive, with explicit function inputs, rather than a second
end-to-end execution command. Importing it does not start an analysis.

| Methods topic | Source and entry points | Required inputs |
| --- | --- | --- |
| Connectivity and threshold programs | `graph.NetworkEngine.scenario`, `programs.evaluate`, `programs.balance`, `programs.curve_cost` | Physical fragment masses, graph connections, system lengths, physical heights and predicted costs |
| Within-system structural-height permutations | `permutations.within_system_groups`, `permutations.shuffled`, `permutations.permutation_results` | Fixed central height vector, each world's engine and local-to-full unit indices; seeds 0 through 4999 |
| Alternative hydrographies | `mhv.load_engine`, `mhv.native_graph` | Included compact engines, or prepared native MHV links and fixed obstruction positions |
| Measurement and inventory uncertainty streams | `uncertainty.bootstrap_median_draws`, `uncertainty.load_commission_population`, `uncertainty.commission_draws` | Retained per-pass head arrays and their inventory record IDs; included current unit/rate table |
| Joint and source-separated physical uncertainty | `uncertainty.scenario_heights` | State described below, a draw ID and paired saved height-fit coefficients |
| Paired cost application | `uncertainty.source_and_joint_curves` | Full-slot source/central/joint heights and cost evaluators, plus the engine's local-to-stable `unit_ids` mapping |
| Spatial EU joined-length target | `eu_target.load_prepared_worlds`, `eu_target.eu_cross`, `eu_target.crossing` | Included prepared SWORD/MHV fragment inputs, current physical heights and predicted costs |
| EU geographic preparation | `eu_geometry.eu_geometry`, `eu_geometry.node_membership`, `eu_geometry.eu_fragment_lengths`, `eu_geometry.build_edges` | SWORD v17c, Natural Earth 1:50-million countries, prepared graph segments and current obstruction/node associations |

`graph.py` retains the grouped-edge array engine used by draw generation and the
alternative hydrographies. The ordinary companion workflow uses the smaller
portable implementation in `analysis/connectivity.py`. Both treat all edges of
one obstruction as one removal and keep zero-length routing connections.

## Input identity and baseline

The prepared scientific arrays retain 21,683 stable slots. They are not the row
positions of the 21,681-row public network table. Populate a full physical-height
vector by `network_obstructions.csv.obstruction_id`, initializing missing slots
to `NaN`. Populate costs by that same identifier. Stable indices 1961 and 19902
remain nonfinite and open before baseline, contribute no paid removal, and are
excluded from permutations. Never remove these indices from an array before
using its original topology indices. Stable index 4090 is a different retained
obstruction. `NaN` in a height vector means an already open connection here,
not an unknown height to be silently discarded.

Use the current public physical heights, covariates, country multipliers, and
cost evaluator. The included inputs contain no heights or prices. Fixed reported
heights must remain physical heights, including values above cost-model bounds.
Those bounds apply inside cost prediction, not removal eligibility.

`programs.evaluate` returns recovery below and at or above each threshold,
removal counts, and recovery requiring both classes. The recovery denominator is
the all-open gain for that exact graph and realization. `curve_cost` uses strict
`height < threshold` selection. Costs are reported only through 40 m.

`source_and_joint_curves` accepts six full 21,683-slot height vectors: the four
source experiments in `NAMES[:4]` order, central heights, and joint heights.
The output of `scenario_heights` already has this full-slot layout. Configure
both cost evaluators with target rows in the same stable-ID order, including
the two permanent-open slots, so `predict(height)` also returns 21,683 prices.
The open slots still need finite predictor placeholders and a positive
construction multiplier in those target rows; their output prices are ignored.
Permanent opens are masked before either evaluator is called. Their predicted
prices are excluded by the open-height mask and never become paid removals.

For an MHV engine, pass its `units` array as the keyword `unit_ids`. Keep every
height vector and evaluator in full-slot order. The adapter maps both heights
and returned prices into that graph's local order after prediction:

```python
engine, units = mhv.load_engine(input_folder / "mhv_full_basins.npz")
connectivity, costs = uncertainty.source_and_joint_curves(
    engine, [scenarios[name] for name in uncertainty.NAMES[:4]],
    central_height, scenarios["joint"], central_cost, bootstrap_cost,
    unit_ids=units,
)
```

The mapping must contain one unique integer stable ID per engine unit. Omitting
it uses identity order and is allowed only for a full-slot SWORD engine. Local
height vectors are rejected even when a mapping is supplied. Direct calls to
`engine.scenario`, `programs.evaluate`, or `curve_cost` instead take local arrays.

## Physical-uncertainty state

`scenario_heights(state, draw, saved)` accepts these explicit entries:

| State key | Meaning |
| --- | --- |
| `known` | Boolean mask of fixed reported structural heights in stable-slot order |
| `fixed_height` | Current physical heights in that order; inferred entries are replaced by the model |
| `head` | Central hydraulic heads for entries where `known` is false |
| `head_draws` | Paired retained-pass bootstrap medians, indexed by draw and in the same inferred-entry order |
| `packs` | `pooled`, `equal_source`, `without_wisconsin` height-model/facility packs for the model uncertainty functions |
| `exact_packs` | All residual donors, sorted by log residual, with log head, equal-facility base weights, facility/source indices and source count |
| `population.commission_units` | Stable unit IDs eligible for false-positive sampling |
| `commission` | Saved Boolean absence draws for those units |

`saved` maps each height variant to its coefficient vector for this draw.
`source/models/height_uncertainty.py` contains the whole-facility coefficient
bootstrap and the exact continuously queried residual ECDF. Query heads are
clamped to model support. The residual bandwidth is 0.35 in natural-log head.
The same unit uniforms and facility counts are paired across appropriate source
experiments. Reported heights remain fixed. Apply the permanent-open slots above
to every returned vector before evaluation.

`source/models/inputs.py` constructs the facility/model and exact residual packs
from its supplied calibration, fitted-model and cross-fitted-residual inputs.
Retain the original full inferred-entry ordering, including the positions that
are subsequently permanently opened, when replaying the original random
streams. Filtering these positions before assigning uniforms changes pairing.

The retained streams use master seed 20260905 with stream 81 for per-record
bootstrap medians and 83 for per-unit inventory sampling. Height fitting and
residual uniforms use seed 20260913 with streams `100 + variant_index` and 200.
Whole-project cost fitting uses seed sequence `[20260905, 90, draw]` in the model
source. An inventory rate is zero for locks, 0.007 for dams and 0.0278 for low-head
dams where inventory presence is uncertain; independently supported or manually
confirmed obstructions are represented as present. Use the actual eligibility
flags and record/unit identities, not a new random reassignment of them.

The source archive does not include the large per-pass arrays, all saved
height-fit coefficients or individual height-realization batches needed for a
new complete uncertainty run. Data S1 and `data/joint_simulations.npz` provide
the reviewed results and the main companion command replays them. This source
discloses how those quantities were generated; it does not make that replay a
fresh fitting or simulation pipeline.

## EU metric

`eu_target.eu_cross` opens all nonfinite-height connections before defining the
original fragments. It then adds eligible EU removals by increasing physical
height, including a whole tie, until unique joined EU-clipped fragment length
reaches 25,000 km. A fragment counts once when it becomes connected to another
original fragment. There is no baseline credit for already open connections.
Costs use the selected records from the same realization. This length is not a
determination of free-flowing-river status. `contract` and `traversal` retain the
independent SciPy connected-component calculation for checking this metric.

`load_prepared_worlds` reads concrete EU metric inputs for SWORD and both MHV
definitions. It returns dictionaries accepted by `crossing`, `contract` and
`traversal`. Pass the current full-slot physical heights and same-realization
prices to `crossing`. Each MHV world uses its own geographically clipped weights;
global MHV component masses must not be substituted for EU weights.

## Runtime and sources

The recorded physical-network runtime was Python 3.10.14, NumPy 2.0.2, pandas
2.2.3 and Numba 0.60.0. The companion's smaller pinned environment executes the
ordinary processed-input workflow and does not include Numba. The archived
Numba kernels therefore have separate requirements. SciPy is needed for the
independent graph traversals. Optional geographic preparation requires DuckDB
with its spatial extension, GeoPandas, Shapely and pyproj. No dependencies are
installed or geographic data fetched by importing these modules.

The SWORD source is version v17c:
[Gearon et al., SWORD release](https://zenodo.org/records/22259077).
The alternative hydrographies use MERIT Hydro Vector as described by
[Lin et al. (2019)](https://doi.org/10.1029/2019WR025287),
[Yamazaki et al. (2019)](https://doi.org/10.1029/2019WR024873), and the
[SWORD–MERIT translation of Wade et al. (2025)](https://doi.org/10.1029/2024WR038633).
The country polygons are
[Natural Earth Admin 0 countries, 1:50 million](https://www.naturalearthdata.com/downloads/50m-cultural-vectors/50m-admin-0-countries-2/).
See the input schema and the study's data-source citations for versions and
scientific definitions. Original source-dataset rights and terms remain in
force; the repository's original-data license does not replace them.

Packaging changes are limited to explicit inputs, local imports, removal of
project-specific filesystem/administration code, disabling JIT cache writes,
and one neutral metadata-column name. Numerical kernels retain their original
logic. Thin orchestration adapters expose the original scenario ordering and
pairing without the authors' batch scheduler or file-replay machinery.
