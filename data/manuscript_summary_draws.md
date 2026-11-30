# Saved manuscript summary draws

[`manuscript_summary_draws.csv`](manuscript_summary_draws.csv) contains 2,000
primary joint realizations, paired by `simulation_id` with
[`joint_simulations.npz`](joint_simulations.md). These values were extracted from
the existing saved results and height realizations, without generating new draws.

| Column | Units | Meaning |
| --- | --- | --- |
| `simulation_id` | identifier | Original paired draw, 0 through 1999 |
| `balance_height_m` | m | Saved SWORD crossing refined on a 0.001 m grid, where below-threshold and at-or-above-threshold recovery are closest |
| `superfragmenter_count_below_7_6_m` | count | Present members of the fixed 217-obstruction superfragmenter set whose physical height is strictly below 7.6 m |
| `superfragmenter_count_at_or_above_7_6_m` | count | Present members of that set whose physical height is at least 7.6 m |

Superfragmenters are the 217 rows with `focal_gain_rank <= 217` in
[`network_obstructions.csv`](Data_S1/network_obstructions.csv). Their identities
remain fixed; individual heights and inventory presence vary by realization.
Absent members contribute to neither count, so the two counts can sum to less
than 217. The central below-7.6 m count is 87 and differs from the joint median.

`reproduce.py` checks draw alignment and counts, checks that each refined balance
lies within the crossing interval of the supplied 0.1 m curves, and reports the
5th percentile, median and 95th percentile of these columns in `summary.json`.
NumPy's default linear quantile interpolation gives balance heights of
18.001, 23.001 and 25.69525 m, and below-7.6 m counts of 82, 86 and 90.
