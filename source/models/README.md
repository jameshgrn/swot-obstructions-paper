# Model methods source

This directory archives the custom structural-height and removal-cost methods
used for the paper. It is separate from the small `analysis/` modules and
`reproduce.py`, which apply saved parameters and replay saved results. Importing
these files does not fit a model, draw a bootstrap, download data or write results.

| File | Method |
| --- | --- |
| `height_basis.py` | Inverse facility-record weights and the log-head spline basis |
| `height_model.py` | Pooled monotone fit, source-weight sensitivities and four-fold facility tuning |
| `height_workflows.py` | Full fits and out-of-facility-fold residuals using prepared outer-fold labels; saved-split interval evaluation |
| `height_validation.py` | Gaussian log-head weights, literal weighted empirical quantiles and facility-weighted coverage |
| `height_uncertainty.py` | Whole-facility coefficient bootstrap and continuous-head residual selection, sharing facility counts |
| `cost_basis.py` | Training-local U.S. spline basis, standardization and weighted Huber fitting |
| `cost_projection.py` | Monotone structural-height and discharge contributions with weighted recentering |
| `cost_validation.py` | Project separation, training-local preprocessing, one-standard-error selection and held-out scores |
| `cost_tuning.py` | Selection and fitting using exact prepared training, held-out and repeated inner maps |
| `cost_weighting.py` | Complete monetary-observation membership, fixed allocation shares and training-local common weight normalization |
| `cost_uncertainty.py` | Complete-project bootstrap with fixed supplied penalties and saved-fit height substitution |
| `inputs.py` | Lossless saved-map decoding, explicit input unpacking and height/residual pack construction |
| `inputs/` | Minimal native fitting/calibration tables, fixed monetary weights, exact saved split maps, numeric height models and residuals |

The height fit uses a prepared calibration table with `record_id`, `facility`,
`source`, `head_m`, `height_m` and saved `outer_fold` labels. The primary fit gives
each facility total weight one. The equal-source and Wisconsin-omitted alternatives
are separate sensitivities. Point-model tuning uses four facility folds. Out-of-fold
residuals use the prepared five outer folds. Interval evaluation needs the saved
fit/calibration/test facility ledger and its split-specific fits. Those tests are
reused development evaluation, not an independent final validation claim.

Program queries clamp to fitted head support. Residual weights use all eligible
donor rows, a Gaussian bandwidth of 0.35 in natural-log head, and inverse retained
rows per facility. The inverse empirical CDF is literal and left-continuous, with
no nearest-neighbor lookup, tail truncation or quantile interpolation. Whole-facility
bootstrap counts affect the coefficient fit and residual weights in the same draw.
`inputs.load_height_inputs(folder)` reads the supplied calibration, numeric models
and cross-fitted residuals. `inputs.prepare_height_packs(calibration, models,
residuals)` constructs the actual fixed-basis and sorted residual packs, including
the facility mapping. It performs no fit or resampling. The supplied interval
ledger and split-specific numeric models support the held-out coverage evaluation.
From the repository folder, the saved validation inputs compose directly:

```python
import json
from pathlib import Path
from source.models import inputs, height_workflows

folder = Path("source/models/inputs")
calibration, models, residuals = inputs.load_height_inputs(folder)
ledger = json.loads((folder / "height_interval_splits.json").read_text())
saved = json.loads((folder / "height_validation_models.json").read_text())
predictions, coverage = height_workflows.evaluate_saved_splits(calibration, ledger, saved)
```

`height_workflows.fit_and_cross_validate(calibration, models)` accepts the same
loaded model dictionary. That call performs fitting and tuning. Required model
fields, calibration columns, row counts and outer-fold labels are checked before
its first fit. The earlier `pooled_head_only_all` full-model key and repeat-to-model
validation dictionaries remain accepted.

Cost fitting requires the prepared common-price response, original project IDs,
five predictor fields, construction multipliers, full reference table and complete
monetary-weight ledger. `cost_weighting.configure(reference, ledger)` installs
the recorded normalization wrappers explicitly. Shared allocated totals retain
their complete membership denominators, including nonfitting members; selecting a
training subset or repeated project copies changes only the one common scale.
`classify` is preserved as evidence-processing source. It additionally requires
the complete-membership JSON, financial-basis JSON and pre-filter programme-
membership CSV named in that routine. Those source-evidence context files are
not bundled here. Fitting and project bootstraps use the supplied fixed ledger
and do not call `classify`.

`cost_tuning.configure(run_root, project_root)` expects `evidence/candidate_fit.csv`,
`evidence/monetary_observation_weights.csv`, `protocol.json`, and `split_maps/tasks.csv`.
Each task also needs its original `training.csv`, `heldout.csv` and
`inner_assignments.csv`. It uses five repeated ten-fold inner assignments, 25
candidate penalties and the one-standard-error rule. The prepared task set has
50 outer validation tasks, 87 additional-source project holdouts, one U.S.
benchmark and one full-data fit.
`inputs.materialize_cost_inputs(destination, input_folder)` restores these exact
prepared tables and maps into a new directory, preserving task membership and row
order. The compressed maps use numeric record indices linked to the supplied
record-ID order and load with `allow_pickle=False`. The decoder is included in
full. `run_configured_task` is an explicit fitting operation,
separate from the reader-facing reproduction command.
In its completion record, `model_path` is relative to the configured `run_root`;
`model_path_base` records `run_root`. Resolve it as `run_root / result["model_path"]`.
The run directory may be outside `project_root`.

`FastCandidate(fit, target, alphas, draw)` samples complete projects with the original
seed stream, counts repeated copies in weight normalization, and uses the supplied
selected penalties. Constructing it fits models and is intentionally outside
`reproduce.py`. `CentralA11Evaluator(bundle, target, deployment)` applies a supplied
saved ensemble without fitting; `cost_uncertainty.deployment` supplies its small
local dependency namespace. A sampled physical height is used unchanged for
eligibility and as the height supplied to bounded cost prediction. Construction
multipliers apply once. No monetary anchor or residual smearing is introduced.

The manuscript's age-predictor diagnostic used an earlier 596-record U.S.
population, with 257 complete-age records. The current removal-cost fitting
table contains 585 U.S. records, including 581 from Duda. These counts describe
different analysis populations. The age diagnostic is not regenerated by the
central reproduction command.

The numerical routines are extracted from the study's original implementations.
Package imports and explicit input configuration replace project-local paths.
Selected larger-driver statement blocks are wrapped with arguments and returned
tables, comments about development history are omitted, and Numba disk caching is
disabled. No numerical model, tuning rule, weight rule or random-stream formula is
changed. The included minimal native fitting table retains every field used by the
fitter, its original row order and original numeric tokens. It omits historical
prediction and annotation columns. Input unpacking does not reproduce the raw
inventory assembly, cost-source extraction or numerical runtime automatically.

The fitting code uses NumPy, pandas, SciPy, scikit-learn and threadpoolctl. The
continuous-head simulation kernel also uses Numba. These are source-method
dependencies, separate from the three packages needed by `reproduce.py`. The
cost fits were recorded with Python 3.11.6, NumPy 2.4.4, pandas 3.0.2, SciPy 1.17.1
and scikit-learn 1.8.0. Exact historical height fitting/simulation also depends on
its recorded numerical runtime and prepared inputs. The physical simulation
runtime used Python 3.10.14, NumPy 2.0.2, pandas 2.2.3 and Numba 0.60.0. Numba
is optional for importing these sources, but calling the compiled ECDF kernel
without it raises an explicit error. No new fitting or simulation was performed
when assembling this archive.
