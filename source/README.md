# Scientific analysis source

The guides below describe the numerical routines and their inputs.
They link each step to the corresponding section of the Methods.

[reproduce.py](../reproduce.py) applies the fitted parameters to processed
data and summarizes saved results. To generate measurements or fit models,
use the routines below with the inputs listed in each guide.

| Directory | Scientific coverage | Corresponding Methods |
| --- | --- | --- |
| [measurement/](measurement/README.md) | River-profile and lake pairing, screening, duplicate handling, acquisition aggregation, head resampling and gauge comparisons | Obstruction inventory and SWORD association; upstream/downstream comparisons; head estimation and filtering; duplicate resolution; gauge comparison |
| [models/](models/README.md) | Pooled head–height fitting, validation and conditional residuals; removal-cost fitting, monotone projections, weighting, tuning, validation and bootstrap primitives | Structural-height estimation and validation; removal-cost model construction; fitting and validation; program uncertainty |
| [network/](network/README.md) | Graph calculations, alternative hydrographies, inventory/head/height uncertainty, height permutations and EU unique-fragment reconnection | Connectivity calculation and permutation test; program uncertainty; European river-reconnection scenario |

## Inputs and environments

[Data S1](../data/Data_S1/README.md) contains the public measurement, calibration,
cost-record, network and result tables. Some generation routines also use retained
pass observations, prepared calibration/fold information, graph/geometry inputs
or saved random streams. The component notes distinguish supplied inputs from
those obtained or prepared using the cited source datasets.

[requirements.txt](../requirements.txt) lists the packages for the central
reproduction. Each component guide lists the additional software and data
needed to generate the inputs. The repository excludes the full satellite
and geographic datasets and intermediate bootstrap arrays.

The [measurement guide](measurement/README.md#half-dependency) explains
how the Prior-lake screen preserves acquisition identity. The
[Data S1 guide](../data/Data_S1/README.md#reading-the-files) defines the
released tables and their units.

The [MIT license](../LICENSE) covers the study code. Third-party dependencies
retain their own licenses.
