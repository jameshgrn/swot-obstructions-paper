# Scientific analysis source

These modules provide the study's custom numerical routines and documented
correctness and interface fixes. The component guides describe their inputs and
connect them to the accompanying Methods. The original Prior-lake MAD routine
is retained explicitly for reproducing the as-used processing.

The central entry point remains [reproduce.py](../reproduce.py). It uses processed
data and saved fitted parameters. The generation routines below are provided for
inspection and reuse with their documented prepared inputs; they are not launched
by the central entry point.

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

Use the component dependency and runtime notes when examining generation code.
The small [requirements.txt](../requirements.txt) is for the central reproduction;
it is not a claim that every extraction or fitting module uses only those packages.
Large satellite and geographic datasets and all historical intermediate arrays
are not duplicated in this repository.

The original calculation kernels are retained alongside documented fixes to row
alignment, stable-ID mapping and input/output handling. The measurement guide
distinguishes the corrected default filter from the explicitly preserved as-used
routine. The supplied processed data, height models and saved results include
the repeated-head correction described in the [Data S1 guide](../data/Data_S1/README.md#processing-version).
Running the central entry point does not regenerate those data. Imports, input
paths and module organization are independent of the authors' working checkout. Original study code is covered by the [MIT license](../LICENSE);
third-party dependencies retain their own licenses.
