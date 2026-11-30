# Saved primary joint simulations

`joint_simulations.npz` is a NumPy compressed archive of numeric arrays. Read it
with `numpy.load(path, allow_pickle=False)`. No fitting or simulation generation
is required to replay these results.

| Array | Dimensions | Meaning |
| --- | --- | --- |
| simulation_id | 2,000 | Original paired simulation ID |
| height_threshold_m | 601 | Physical threshold grid, 0–60 m in 0.1 m steps |
| cost_height_threshold_m | 401 | Cost threshold grid, 0–40 m in 0.1 m steps |
| recovery_below_pct | 2,000 × 601 | Recovery from removals strictly below each threshold |
| recovery_at_or_above_pct | 2,000 × 601 | Recovery from removals at or above each threshold |
| recovery_requiring_both_pct | 2,000 × 601 | Recoverable connectivity requiring removals from both classes |
| obstruction_count_below | 2,000 × 601 | Number removed by the below-threshold program |
| obstruction_count | 2,000 | Total obstructions represented as present in each realization |
| removal_cost_usd_2020 | 2,000 × 401 | Paired below-threshold removal cost in 2020 market USD |

Recovery percentages use each realization's all-open recoverable gain, `G_all`.
Counts can differ among realizations because the joint analysis samples inventory
presence. All arrays preserve the same simulation order. Costs and recovery must
remain paired before computing cost per recovery point or program shares.

The replay uses the fifth percentile, median and 95th percentile with NumPy's
default linear quantile interpolation. Below-40 m shares divide each realization's
curve by its own below-40 m total. Incremental programs subtract the lower-threshold
result from the upper-threshold result within each realization before calculating
ratios and percentiles.

These arrays preserve saved joint results; they do not contain the individual
obstruction-height draws or bootstrap model fits needed to generate new simulations.

The additional [manuscript summary draws](manuscript_summary_draws.md) supply the
saved refined balance crossings and superfragmenter counts in the same draw order.
