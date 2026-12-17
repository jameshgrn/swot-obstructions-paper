# Model methods source

These modules fit and evaluate the structural-height and removal-cost models.
The central script `reproduce.py` uses the routines in `analysis/` to apply
saved parameters and summarize the results. Importing the modules does
not run a fit or simulation, download data or write files.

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
residuals use the prepared five outer folds. Interval evaluation uses the saved
fit, calibration and test sets and the fits for each split. Model development
used these same splits, so the coverage estimates describe internal validation.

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

`height_workflows.fit_and_cross_validate(calibration, models)` checks the
model fields, calibration columns, row counts and outer-fold labels before
fitting and tuning. It accepts the model dictionary returned above or the
`pooled_head_only_all` key for the full fit. Validation accepts dictionaries
that map each repeat to its model.

Cost fitting requires the prepared common-price response, original project IDs,
five predictor fields, construction multipliers, full reference table and complete
monetary-weight ledger. `cost_weighting.configure(reference, ledger)` installs
the normalization rules. The denominator for a shared cost includes all
members, even those outside the fitting sample. The normalization factor
depends on the training sample and the number of times each project appears.

The `classify` routine needs two additional JSON files describing project
membership and financial evidence, plus a CSV of project membership before
filtering. The release omits those files. Fitting and project bootstraps
read the supplied weights directly and do not call `classify`.

`cost_tuning.configure(run_root, project_root)` expects `evidence/candidate_fit.csv`,
`evidence/monetary_observation_weights.csv`, `protocol.json`, and `split_maps/tasks.csv`.
Each task also needs its original `training.csv`, `heldout.csv` and
`inner_assignments.csv`. It uses five repeated ten-fold inner assignments, 25
candidate penalties and the one-standard-error rule. The prepared task set has
50 outer validation tasks, 86 additional-source project holdouts, one U.S.
benchmark and one full-data fit. The U.S. benchmark has 429 training records and 93 test records. Green Lane Dam is excluded from training because the test set includes Spanglers Mill Dam, the other member of project YBC001.
`inputs.materialize_cost_inputs(destination, input_folder)` restores these exact
prepared tables and maps into a new directory, preserving task membership and row
order. The compressed maps use numeric record indices linked to the supplied
record-ID order and load with `allow_pickle=False`.
`run_configured_task` fits the model for the selected task.
Resolve the saved model path as `run_root / result["model_path"]`. The
`model_path_base` field identifies `run_root`, which can be outside
`project_root`.

`FastCandidate(fit, target, alphas, draw)` resamples complete projects,
counts repeated copies when normalizing weights and fits models with the
supplied penalties. The central script uses saved fits. For a supplied
ensemble, the evaluator in `cost_uncertainty.py` applies the fit to new
heights. Use `cost_uncertainty.deployment` for its dependencies. The same
sampled structural height determines removal eligibility and enters bounded
cost prediction. Construction multipliers apply once. Predictions have
no monetary anchor or residual smearing adjustment.

The age analysis used the 581 U.S. records from Duda et al., of which 257 had complete age data.
The removal-cost model used 585 U.S. records, including 581 from Duda et al.
The central reproduction command omits the separate age analysis.

The fitting table preserves the row order and numeric precision of the
model inputs. The fitting routines require prepared data. The user must
obtain the original inventories and cost sources separately to reconstruct
those inputs.

The fitting code uses NumPy, pandas, SciPy, scikit-learn and threadpoolctl. The
continuous-head simulation kernel also uses Numba. These are source-method
dependencies, separate from the three packages needed by `reproduce.py`. The
cost fits were recorded with Python 3.11.6, NumPy 2.4.4, pandas 3.0.2, SciPy 1.17.1
and scikit-learn 1.8.0. Reproducing the height fits and simulations requires
the corresponding runtime and prepared inputs. The physical simulation
runtime used Python 3.10.14, NumPy 2.0.2, pandas 2.2.3 and Numba 0.60.0. Numba
is optional for importing these sources, but calling the compiled ECDF kernel
without it raises an explicit error.
