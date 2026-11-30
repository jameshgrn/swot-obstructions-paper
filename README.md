# SWOT river obstructions: data and code

Data and code for **Reconnecting global rivers requires more than removing small
barriers**, by J. H. Gearon, T. M. Pavelsky and G. E. Grant.

The manuscript is unpublished. Paper and archive identifiers will be added when
available.

## Contents

| Files | Contents |
| --- | --- |
| [Data S1](data/Data_S1/README.md) | 32 CSV tables with matching dictionaries, units and source references |
| [Graph](data/graph/README.md) and [models](data/models/README.md) | Four graph CSVs and fitted height/cost parameters |
| [Joint simulations](data/joint_simulations.md) | Saved paired results used to reconstruct seven summary tables |
| [Manuscript summary draws](data/manuscript_summary_draws.md) | Refined balance heights and below-7.6 m superfragmenter counts |
| [Analysis source](source/README.md) | Measurement, model fitting, validation, uncertainty, network and EU calculations |
| [reproduce.py](reproduce.py) and [analysis/](analysis/) | Central reproduction script and its calculation routines |
| [SHA256SUMS](SHA256SUMS) | Input and code checksums |

The CSVs can be read without installing software.

## Reproduce the central results

Use Python 3.11 or later. Verification used Python 3.11.6 and the versions in
[requirements.txt](requirements.txt).

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

The script takes a few minutes and runs offline after installation, without API
keys. It checks file identities and table dictionaries, compares calculations
with Data S1, and prints `All checks passed`. Results are written to CSVs and
`results/summary.json`. To preserve an earlier run, use
`python reproduce.py --output-dir results_run2`.

The run applies the saved height and cost models, recalculates SWORD connectivity
and removal programs, and summarizes saved uncertainty, gauge/cost validation,
height permutations and hydraulic heads. Physical curves span 0–60 m; costs
cover 0–40 m. Central estimates use fixed heights and inventory. Uncertainty
summaries use saved paired realizations, with ratios calculated before quantiles.

## Methods and interpretation

The [source guide](source/README.md) maps the analysis routines to the Methods,
prepared inputs and dependencies beyond the three reproduction packages.
Generating measurements or fitting models requires the inputs described there;
the reproduction command uses processed data and saved results.

The [measurement guide](source/measurement/README.md) documents the MAD fixes
and preserved as-used routine. [Data S1](data/Data_S1/README.md#processing-version)
records the processing version, definitions and limitations. Full satellite and
geographic archives, intermediate bootstrap arrays and publication artwork are
not bundled.

Hydraulic head and structural height are distinct. Removal costs are first-order
model estimates in 2020 market U.S. dollars. Recovery is relative to opening all
retained obstructions. The EU
reconnection scenario does not establish free-flowing-river status.

## Citation and reuse

See [CITATION.cff](CITATION.cff) for citation metadata. Cite the paper and archived
release when available; deposit a versioned snapshot before publication.
Code uses the [MIT license](LICENSE). Original data use [CC BY 4.0](DATA_LICENSE.md),
subject to the listed third-party terms.

Contact: [James H. Gearon](mailto:jake.gearon@gmail.com).
