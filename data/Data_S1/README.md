# Data S1

Supporting data for *Reconnecting global rivers requires more than removing small barriers*.

This folder contains 32 data tables and 32 matching data dictionaries, all in CSV format. Each dictionary has the same base filename as its data table, followed by `_dictionary.csv`. The dictionaries define the columns, units, missing values and categorical labels. This README describes what each table contains and how the tables relate to one another.

## Reading the files

Files use UTF-8 and standard CSV quoting. Read identifiers as text. An empty field is missing or inapplicable, whereas zero is a value. Boolean fields use `true` and `false`. The literal `infinite` in river-system ratio summaries has the meaning described under that table.

Hydraulic head is the upstream–downstream water-level difference. Structural height is the physical obstruction height, reported by a source or inferred using the pooled head–height model. Both are expressed in meters, but they describe different quantities.

In the recovery tables, `G_all` is the connectivity gain from opening all retained obstructions relative to the all-blocked network. Recovery percentages use the appropriate `G_all` for that realization or hydrography. The network table's `focal_gain (g_i)` instead stores a DCI fraction. Its units and conversion are described below.

Modeled removal-program costs are in 2020 market U.S. dollars. Columns with `billion_usd_2020` in their names use billions of those dollars. The cost-record table also contains source-reported native-currency amounts and costs expressed on a common construction-price basis in separate columns. `p05`, `p50` and `p95` identify the fifth percentile, median and 95th percentile. The population and source of uncertainty are described for each table.

## Linking records

- For DL-GROD records, link `measurements.csv.dl_grod_id` to `network_obstructions.csv.source_record_id` with `inventory_source = DL-GROD`. The study's network `obstruction_id` is a separate identifier.
- `subnetwork_id` links the network-obstruction, map-segment and river-system tables. `reach_id` in the network and segment tables refers to SWORD v17c. The measurement table uses `snapped_reach_id` for that identifier.
- `facility_id` links the two gauge-validation tables. Acquisition rows additionally use `swot_granule_id`.
- `record_id` links cost-validation predictions to removal-cost records. `omitted_project_id` in project-omission results refers to `project_id` in the removal-cost records.
- `simulation_id` identifies a realization within its table. Permutation rows use `hydrography` and `permutation_id` together. Structural-height validation rows use `record_id` and `validation_repeat` together.

The Methods in the accompanying paper describe measurement selection, model fitting and uncertainty calculations. The descriptions below give the definitions and conventions needed to read these CSVs.

## Measurements and network obstructions

### Measurement and network datasets

The network combines 20,535 accepted SWOT measurements, 543 provisional SWOT
estimates and 602 reported-height records. Of the 602 `GDW_record` rows, 418
originate in the GDW inventory and 184 in DL-GROD. Thus `GDW_record` describes the
height/measurement status, while `inventory_source` describes the record's
inventory. The 248 GDW additions discussed in Methods are a subset of this final
population.

[measurements.csv](measurements.csv) · [dictionary](measurements_dictionary.csv)  
[network_obstructions.csv](network_obstructions.csv) · [dictionary](network_obstructions_dictionary.csv)

`measurements.csv` contains 20,535 accepted SWOT hydraulic-head estimates, one row per obstruction. Each head is a median across retained passes. At each site we resampled the retained passes with replacement 2,000 times. We kept the sign of each resampled median when calculating the site percentiles. A negative lower limit means that some resamples gave a higher water surface downstream than upstream. The 0.1 m threshold applies to the observed site median. We excluded Cannonsville Reservoir (DL-GROD 6780) from the measurement and network datasets because two of the four passes sampled the wrong upstream water body. The two remaining passes fell short of the three required for a site estimate. The table includes identifiers, location, pass count, resampling uncertainty and `head_estimator`, whose categories follow the accompanying Methods.

`network_obstructions.csv` contains 21,680 obstruction units used in the connectivity and removal-cost analyses. For accepted SWOT records, `structure_type` matches the category in `measurements.csv`. Hydraulic heads are accepted SWOT measurements or provisional estimates, as indicated by `measurement_status`. `GDW_record` identifies the 602 obstructions with reported GDW structural heights and no retained SWOT estimate, regardless of `inventory_source`. Their hydraulic-head fields are blank. `height_source` is `reported_GDW` for reported heights used directly and `pooled_model` for heights inferred from SWOT hydraulic head. `height_gdw_id` identifies the GDW record for each reported height and is blank for pooled-model estimates. Cost-model bounds are applied during prediction. The table retains the physical heights, central removal-cost predictions, river attributes and single-obstruction connectivity gains. `focal_gain (g_i)` is the increase in global river-length-weighted DCI from removing one obstruction while all other retained obstructions remain closed. It is stored as a DCI fraction. Multiply by 100 to obtain global DCI percentage points.

`obstruction_id` is the identifier assigned to each network obstruction in this study. `source_record_id` is the original inventory identifier, used together with `inventory_source` (`DL-GROD` or `GDW`). `subnetwork_id` is SWORD v17c's globally unique connected-component identifier for the matched reach ([SWORD variable definitions](https://zenodo.org/records/22259077)).

To reconstruct the continent medians in the Figure 1 inset, group measurements by the first digit of `snapped_reach_id` using the mapping below. Take the median absolute `hydraulic_head_m` within each continent.

| First digit | Continent |
| --- | --- |
| `1` | Africa |
| `2` | Europe |
| `3`, `4` | Asia |
| `5` | Oceania |
| `6` | South America |
| `7`, `8` | North America |

## Validation and head–height calibration

### Gauge acquisition comparisons

[gauge_acquisitions.csv](gauge_acquisitions.csv) · [dictionary](gauge_acquisitions_dictionary.csv)

gauge_acquisitions.csv contains 1,025 matched acquisition comparisons. facility_id together with swot_granule_id identifies each row. 

Both measurement pathways use horizontal projection for swot_head_m in the reported validation. profile_projection_head_m is the alternative fitted-profile estimate for estimator comparisons. It is unavailable for three Sumner observations.

### Gauge-facility summaries

[gauge_facilities.csv](gauge_facilities.csv) · [dictionary](gauge_facilities_dictionary.csv)

gauge_facilities.csv contains one row for each of the 28 validation facilities and summarizes 1,025 matched SWOT-gauge acquisitions. Join it to gauge_acquisitions.csv using facility_id. 

Mean and median absolute errors summarize the acquisition-level errors at each facility. The two median heads use the same matched acquisitions.

### Structural-height calibration records

[structural_height_calibration_records.csv](structural_height_calibration_records.csv) · [dictionary](structural_height_calibration_records_dictionary.csv)

structural_height_calibration_records.csv contains all 5,990 paired hydraulic-head and reported structural-height records. 

calibration_source retains the source labels. height_definition and head_definition retain each source's measurement definitions. residual_fold identifies the five-fold grouping used for cross-fitted residuals.

### Structural-height calibration bins

[structural_height_calibration_bins.csv](structural_height_calibration_bins.csv) · [dictionary](structural_height_calibration_bins_dictionary.csv)

structural_height_calibration_bins.csv contains 19 descriptive bins based only on hydraulic head. There were 20 requested head-quantile bins, with tied boundaries combined to give 19. Each facility has total weight one across all its calibration records. facility_weight_sum can be fractional when records from one facility fall in different bins. Medians and quartiles use these weights. Minima and maxima are observed extrema.

predicted_structural_height_m is the saved pooled-model prediction at hydraulic_head_median_m. The model was not refit to bin medians.

### Structural-height model curve

[structural_height_model_curve.csv](structural_height_model_curve.csv) · [dictionary](structural_height_model_curve_dictionary.csv)

structural_height_model_curve.csv provides the central pooled-model structural-height prediction and its fixed-fit nominal 90% prediction band on one saved hydraulic-head grid.

### Held-out structural-height validation

[structural_height_validation_records.csv](structural_height_validation_records.csv) · [dictionary](structural_height_validation_records_dictionary.csv)

structural_height_validation_records.csv contains 5,997 validation records. record_id together with validation_repeat identifies each row. 

All rows evaluate the nominal 90% structural-height prediction interval. Residuals from facilities with similar hydraulic heads receive more weight through a Gaussian kernel in log head (bandwidth 0.35), with equal base weight per facility. Bounds use the fifth and 95th percentiles of the weighted log-height residuals.

validation_repeat identifies five repeated tests with whole facilities held out of model fitting and the residual donor pool. These repeats are distinct from residual_fold in the calibration table. within_interval includes the prediction bounds.

### Structural-height validation summary

[structural_height_validation_summary.csv](structural_height_validation_summary.csv) · [dictionary](structural_height_validation_summary_dictionary.csv)

structural_height_validation_summary.csv summarizes nominal 90% prediction-interval tests with facilities held out. The All row pools sources and counts each tested facility once across sources and repeats, so the source facility counts need not sum to All. validation_row_count counts repeated test appearances. Coverage averages outcomes within each facility and then gives facilities equal weight. Both width factors use upper/lower interval bounds. The row median and facility-weighted geometric mean summarize that ratio in different ways.

## Hydraulic-head summaries

For sums of hydraulic head and shares of those sums, each negative resampled median contributes zero. The site intervals in measurements.csv use the signed medians.

### Hydraulic-head histogram

[hydraulic_head_histogram.csv](hydraulic_head_histogram.csv) · [dictionary](hydraulic_head_histogram_dictionary.csv)

hydraulic_head_histogram.csv contains the bin counts and pointwise resampling quantiles for Figure 2A. There are 47 hydraulic-head bins for each of three structure types, giving 141 rows. measurement_count uses the reported obstruction-level head estimates. count_p05, count_p50 and count_p95 summarize the bin counts across saved pass resamples. These quantiles can be fractional because the quantile calculation interpolates between counts.

### Head and focal-gain concentration

[head_and_gain_concentration.csv](head_and_gain_concentration.csv) · [dictionary](head_and_gain_concentration_dictionary.csv)

head_and_gain_concentration.csv contains 501 positions on the cumulative curves in Figure 2B. All six columns use percentages. Heads and focal gains are ranked separately from largest to smallest. The head curve uses 20,535 measurement records, while the focal-gain curve uses 21,680 network records. A shared obstruction_share_pct refers to these separate rankings, not the same set of obstructions.

head_share_pct uses the reported head estimates. The three head-share quantiles summarize the saved pass resamples at each position on the curve.

### Independent GDW matches

[independent_database_matches_by_head.csv](independent_database_matches_by_head.csv) · [dictionary](independent_database_matches_by_head_dictionary.csv)

independent_database_matches_by_head.csv contains the four hydraulic-head bins shown in Figure 2C. An independent match is a match to a Global Dam Watch (GDW) record whose original source is independent of GROD.

The counts and matched_pct use the reported hydraulic-head estimates. During pass resampling, match status stays fixed while resampled heads can move records between bins. matched_p05_pct, matched_p50_pct and matched_p95_pct summarize the resulting matched percentages.

Bins include the lower boundary and exclude the upper boundary. The highest bin has no upper limit, indicated by a blank bin_right_m.

### Hydraulic-head summary statistics

[hydraulic_head_summary_statistics.csv](hydraulic_head_summary_statistics.csv) · [dictionary](hydraulic_head_summary_statistics_dictionary.csv)

hydraulic_head_summary_statistics.csv contains 11 summaries of the accepted hydraulic-head measurements and their saved pass-resampling percentiles. Units are supplied for each row. Class-specific rows describe median heads and shares of summed head for low-head dams, dams and locks. The other rows describe the full measurement cohort. head_gini is the Gini coefficient of hydraulic head, and unmatched_head_share_pct is the share of summed head at obstructions without an independent GDW match.

top10_head_share_pct uses the largest 10% of head estimates, rounding the number of records up to a whole record. estimate uses the reported heads. p05, p50 and p95 summarize the statistic across saved pass resamples.

## River-network connectivity

### River map segments

[map_segments.csv](map_segments.csv) · [dictionary](map_segments_dictionary.csv)

map_segments.csv contains 270,625 map segments. 

reach_id joins to SWORD v17c reaches. subnetwork_id is the official SWORD connected-component identifier for that reach. Geometry is not included.

fragment_id identifies a connected fragment with retained obstructions present. fragment_length_km is that fragment's total physical length, repeated on every member segment row. It is not a per-segment length, and repeated fragment lengths must not be summed across rows.

### Reachable river length

[reachable_length_summary.csv](reachable_length_summary.csv) · [dictionary](reachable_length_summary_dictionary.csv)

reachable_length_summary.csv contains the two removal scenarios summarized in the Figure 3 caption. Each scenario removes obstructions with structural height strictly below height_threshold_m. Each of 2,000 saved realizations produces one median reachable length across river segments. The three length columns give the fifth percentile, median and 95th percentile of those simulated medians, in kilometers.

### Connectivity recovery by height threshold

[physical_recovery_curves.csv](physical_recovery_curves.csv) · [dictionary](physical_recovery_curves_dictionary.csv)

physical_recovery_curves.csv contains the Figure 4A joint-simulation summaries at 750 structural-height thresholds from 0 to 500 m. The below-threshold program removes obstructions with height strictly below height_threshold_m. The other program removes obstructions at or above it. Recovery is expressed as a percentage of the all-open recoverable gain, G_all, in each realization. Some recovery requires removals from both groups, so the two recovery curves need not sum to 100%.

Removal-share columns describe the below-threshold program. Each share is the number removed divided by the number of obstructions retained in that realization, multiplied by 100. All percentile columns summarize 2,000 saved joint realizations after the recovery and removal shares have been calculated within each realization.

### Joint-connectivity summary

[joint_connectivity_summary.csv](joint_connectivity_summary.csv) · [dictionary](joint_connectivity_summary_dictionary.csv)

joint_connectivity_summary.csv contains obstruction-count and requires-both recovery summaries from the primary joint simulations at 601 structural-height thresholds from 0 to 60 m. Suffixes p05, p50 and p95 identify the fifth percentile, median and 95th percentile across 2,000 joint realizations. Counts include only obstructions represented as present within each realization. The below-threshold class uses height strictly below height_threshold_m. The other class includes heights at or above it. The number of obstructions present varies with inventory sampling.

The requires-both quantity is the within-realization residual after subtracting the recovery from each separate removal program from the global all-open recoverable gain, G_all. It is expressed as a percentage of G_all before percentile summarization.

### River-system removal results

[river_system_results.csv](river_system_results.csv) · [dictionary](river_system_results_dictionary.csv)

river_system_results.csv contains results for 3,027 SWORD v17c subnetworks in Figure 5, including subnetworks with no mapped obstructions. The removal scenario selects obstructions with structural height below 7.6 m. Percentiles and outcome probabilities summarize 2,000 joint simulations.

subnetwork_id is the official SWORD connected-component identifier and joins to subnetwork_id in network_obstructions.csv and map_segments.csv. river_name is blank where a SWORD trunk-river name is unavailable. obstruction_count includes all retained obstructions in the subnetwork, including those above the removal threshold.

global_recovery expresses the subnetwork's contribution in percentage points of global all-open recoverable connectivity, G_all. Removal costs are in 2020 market U.S. dollars. Cost per recovery point is in billions of 2020 market U.S. dollars per percentage point of global recoverable connectivity. p05, p50 and p95 identify the fifth percentile, median and 95th percentile.

Cost per recovery point is calculated within each simulation before calculating its quantiles. Simulations selecting no removals have an undefined ratio and are excluded from ratio quantiles. Selected removals with no positive recovery have an infinite ratio, which is included. A blank ratio summary means no defined ratio was available in any simulation. The literal infinite is retained for infinite ratio quantiles. The two outcome probabilities describe how often no removals or no positive recovery occurred.

 Empty river names and ratio summaries have the meanings described above.

## Removal costs and programs

### Removal-cost records

[removal_cost_records.csv](removal_cost_records.csv) · [dictionary](removal_cost_records_dictionary.csv)

The table contains 690 records from 591 projects used to fit the removal-cost model. Related records share a `project_id`. For the 581 records from the USGS compilation, we used its removal classifications with corrections to individual records. The other 109 records come from additional sources. Some projects left parts of the structures in place. The `removal_note` field describes the available evidence. The `height_imputed` flag identifies heights imputed by the source. See `height_note` for other qualifications.

Reported costs included project expenditures, estimates, budgets and contract awards. Some project totals included associated restoration work. The fields `cost_status`, `cost_scope` and `cost_note` describe the type and scope of each amount as far as the sources allow. A budget gives planned spending and a contract award gives the agreed price for specified work. Neither establishes the final payment. The USGS compilation does not consistently separate the costs of demolition and other work. A blank `cost_note` means there is no additional qualification for that amount.

The 598 monetary observations are identified by `cost_observation_id`. Project members may have separate reported costs or share a single total. Where records share a total, the same amount appears on each row. Count it once per monetary observation. For example, the two USGS amounts for Elwha and Glines Canyon sum to USD 325 million. We allocated the combined amount in 2020 dollars between the dams in proportion to structural height.

Multiply `project_total_usd_2020_market` by `cost_allocation_share` to obtain `record_cost_market_usd_2020`. Shares can sum to less than one when only some project members appear in this table. The `fitting_weight` determines how much the record contributes to the fit.

The `conversion_price_year` field gives the year used to adjust a reported amount to 2020 prices. For amounts already expressed in 2020 dollars by USGS, it gives the estimate year or the proxy described in `price_year_note`. This year can differ from the removal or payment year. A value of `true` in `price_year_is_proxy` identifies a documented proxy, such as the year work ended. A blank means the proxy status is undetermined.

source_reference gives the bibliographic reference to each source document or dataset. Separate cost and height sources are labeled where applicable. n.d. means that the document’s publication date is not established. It does not refer to the removal year or the year used for cost conversion. source_urls and source_locator identify the documents and relevant passages.

Empty fields are missing or inapplicable.

### Cost-model partial responses

[cost_model_partial_responses.csv](cost_model_partial_responses.csv) · [dictionary](cost_model_partial_responses_dictionary.csv)

cost_model_partial_responses.csv contains the 5,430 fitted response points shown in Figure S2A. Each curve shows modeled cost as one predictor varies while the other predictors are held fixed. relative_modeled_cost is normalized to the modeled cost at reference_predictor_value. units applies to both predictor_value and reference_predictor_value.

Predictor codes:

| Code | Predictor | Units |
| --- | --- | --- |
| structural_height_m | Structural height | m |
| riveratlas_upland_skm2 | Upstream drainage area | km² |
| riveratlas_dis_m3_pyr | Mean annual discharge | m³/s |
| riveratlas_road_density | Road density | m/km² |
| riveratlas_flow_variability_ratio | Flow-variability ratio | dimensionless |

curve_type is ridge_member for an individual fitted model, identified by ridge_penalty. five_member_geometric_mean is the geometric mean of the five model responses, for which ridge_penalty is blank.

Responses for structural height and mean annual discharge are constrained to be nondecreasing. The other predictor responses are unconstrained. Training-data tick marks in Figure S2A can be reconstructed from the removal-cost records.

### Cost-validation predictions

[cost_validation_predictions.csv](cost_validation_predictions.csv) · [dictionary](cost_validation_predictions_dictionary.csv)

cost_validation_predictions.csv contains 3,652 held-out predictions used in Figure S2B–E. Costs are in 2020 market U.S. dollars. Reported costs are the reported or allocated record amounts used as validation targets.

validation_scheme has three values:

- us_benchmark: 93 predictions from the reconstructed U.S. benchmark based on Duda et al.'s public code (Figure S2B).
- external_projects: 109 predictions with each of 86 external projects held out in turn (Figure S2C and E).
- project_grouped_cross_validation: 3,450 predictions from five repeats of ten-fold project-grouped cross-validation across 690 records (Figure S2D).

Use record_id to link to removal_cost_records.csv. A record can appear in more than one scheme or repeat. validation_scheme, record_id and validation_repeat together identify a prediction. validation_fold identifies the held-out fold or project within the scheme. Other cost-record attributes, including structural height and construction-price multiplier, are available through that link. evaluation_weight is the weight used for weighted validation diagnostics and differs from the final-model fitting_weight. Headline unweighted accuracy metrics do not use evaluation_weight.

For the country comparison in Figure S2E, select external_projects and calculate ln(predicted_cost_usd_2020 / reported_cost_usd_2020). The same predictions are used in Figure S2C. They appear only once in this table.

To reproduce the black median points in Figure S2D, select project_grouped_cross_validation, assign 12 quantile bins using pandas.qcut(numpy.log10(reported_cost_usd_2020), 12, duplicates="drop"), then calculate the reported-cost median, predicted-cost median and prediction count within each bin. Include all five test appearances per record.

### Project-omission sensitivity

[cost_project_omission_sensitivity.csv](cost_project_omission_sensitivity.csv) · [dictionary](cost_project_omission_sensitivity_dictionary.csv)

cost_project_omission_sensitivity.csv contains 430 saved results for 86 external cost-evidence projects at five structural-height thresholds: 2, 7.6, 15, 20 and 40 m. Each row compares the total global below-threshold removal cost using the full fitted model with the cost using a model fitted without the named project's cost records. Central structural heights and the removal program are held fixed. Costs are in 2020 market USD. cost_change_pct is 100 times (leave-project-out cost divided by full-fit cost minus one). Positive values indicate higher projected cost after the project is excluded from fitting. omitted_project_id matches project_id in the removal-cost records.

### Removal cost and connectivity recovery

[cost_recovery_curves.csv](cost_recovery_curves.csv) · [dictionary](cost_recovery_curves_dictionary.csv)

cost_recovery_curves.csv contains the Figure 4C joint-simulation summaries at 401 structural-height thresholds from 0 to 40 m. The removal program includes all obstructions with height strictly below height_threshold_m. Total removal costs are in 2020 market USD. Connectivity recovery is a percentage of the global all-open recoverable gain, G_all, in each realization. Cost and recovery shares use the corresponding below-40 m program total within the same realization as their denominator. These shares are fractions on a 0–1 scale.

The fifth percentile, median and 95th percentile summarize 2,000 joint realizations. Recovery percentages and relative shares are calculated within each realization before their quantiles are taken.

### Central scenario curves

[central_scenario_curves.csv](central_scenario_curves.csv) · [dictionary](central_scenario_curves_dictionary.csv)

central_scenario_curves.csv contains deterministic central estimates at 601 structural-height thresholds from 0 to 60 m. These provide the reference lines in the supplementary cost-uncertainty and calibration-sensitivity figures. The estimates use central structural heights, with the pooled head–height calibration where heights were inferred. The below-threshold program removes obstructions with height strictly below height_threshold_m. The other program removes obstructions at or above it. Both recovery fields are percentages of the central global all-open recoverable gain, G_all.

Removal costs describe the below-threshold program and are in 2020 market USD. Costs are reported through 40 m. Above 40 m, cost cells are blank because those projections are unreported.

### Removal-program cost per recovery point

[program_cost_per_recovery_point.csv](program_cost_per_recovery_point.csv) · [dictionary](program_cost_per_recovery_point_dictionary.csv)

`program_cost_per_recovery_point.csv` gives cumulative cost per percentage point of connectivity recovery for the five structural-height thresholds used in Table S3. Table S3 reports removal counts, total costs and sensitivity to omitting individual projects. The cumulative ratios are provided here. Table S4 gives incremental ratios for successive height bands. The fields `p05`, `p50` and `p95` give the fifth percentile, median and 95th percentile across 2,000 joint simulations.

Within each simulation, total removal cost is divided by connectivity recovery expressed in percentage points of global all-open recoverable gain, G_all. The ratio is calculated before its quantiles. Values are in 2020 market U.S. dollars per percentage point of global recoverable connectivity.

### Incremental gain and cost shares

[incremental_gain_cost_shares.csv](incremental_gain_cost_shares.csv) · [dictionary](incremental_gain_cost_shares_dictionary.csv)

incremental_gain_cost_shares.csv contains the five height bands shown in Figure 4D. Bands are added successively as the removal program expands toward all obstructions below 40 m. Band lower boundaries are inclusive and upper boundaries are exclusive. The first band contains heights below 2 m.

Recovery and cost shares are percentages of the corresponding totals for the below-40 m program. The central shares are differences between median cumulative shares at the band's endpoints. recovery_cost_share_ratio divides the recovery share by the cost share. A value above one indicates a larger share of recovery than cost.

The ratio bounds are the fifth and 95th percentiles of ratios calculated within each of the 2,000 joint realizations. The central ratio is calculated from the displayed shares.

### Incremental removal costs

[incremental_removal_costs.csv](incremental_removal_costs.csv) · [dictionary](incremental_removal_costs_dictionary.csv)

incremental_removal_costs.csv contains the Table S4 summaries for five successive expansions of the removal program. Each row adds obstructions with structural height H satisfying lower_height_m <= H < upper_height_m, with all obstructions below lower_height_m already removed.

Within each of 2,000 joint simulations, added cost and recovery were calculated as the upper-threshold program result minus the lower-threshold program result. Added cost per recovery point was calculated from those paired differences before taking percentiles. p05, p50 and p95 are the fifth percentile, median and 95th percentile across simulations.

Costs are in 2020 market U.S. dollars. Recovery is expressed in percentage points of global recoverable connectivity, G_all, the gain from opening all obstructions relative to the all-blocked network.

### Paired global cost and recovery

[global_joint_cost_gain_draws.csv](global_joint_cost_gain_draws.csv) · [dictionary](global_joint_cost_gain_draws_dictionary.csv)

global_joint_cost_gain_draws.csv contains 2,000 paired results from the primary joint simulations of global removals below 7.6 m. Each row gives modeled removal cost, connectivity recovery and cost per recovery point from the same realization. The two monetary columns are in billions of 2020 market USD. recovery_pct expresses connectivity recovery as a percentage of the global all-open recoverable gain, G_all, within the realization. Cost per recovery point is removal_cost_billion_usd_2020 divided by recovery_pct, in billions of 2020 market USD per percentage point of global recoverable connectivity.

### EU 25,000 km target simulations

[eu_25000km_target_draws.csv](eu_25000km_target_draws.csv) · [dictionary](eu_25000km_target_draws_dictionary.csv)

eu_25000km_target_draws.csv contains the outcomes of 2,000 joint simulations of the European Union reconnection scenario. In each simulation, obstructions are selected in increasing structural height until at least 25,000 km of unique EU-clipped original-fragment length is joined. Obstructions with the same height are included together. Each row gives the cost, removal count, maximum included structural height and joined length at the first target crossing.

Joined length counts the unique EU-clipped portions of original river fragments connected by the selected removals. It can exceed the target. This measure does not establish that the joined length meets the EU definition of free-flowing rivers.

simulation_id identifies the simulation within this table. All fields are complete.

## Sensitivity and permutations

### Sensitivity scenario curves

[sensitivity_scenario_curves.csv](sensitivity_scenario_curves.csv) · [dictionary](sensitivity_scenario_curves_dictionary.csv)

sensitivity_scenario_curves.csv contains eight sensitivity scenarios at 601 structural-height thresholds from 0 to 60 m. Each row represents one scenario and threshold. Suffixes p05, p50 and p95 identify the fifth percentile, median and 95th percentile across saved realizations. The below-threshold program removes obstructions with height strictly below height_threshold_m. The other program removes obstructions at or above it. Recovery quantities are percentages of the global all-open recoverable gain, G_all, within each realization. Count summaries include only obstructions represented as present in that realization.

Scenario codes:

- measurement: SWOT hydraulic-head resampling only.
- height_fit: Variation in the fitted head–height curve only.
- height_predictive: Individual-height prediction variability around the fixed head–height curve.
- inventory: Mapped-obstruction false-positive presence sampling only.
- cost: Removal-cost model fitting variation only.
- joint_without_head_sampling: Joint uncertainty with hydraulic heads held at their central estimates.
- joint_equal_source: Joint uncertainty with equal total weight for each head–height calibration source.
- joint_without_wisconsin: Joint uncertainty with Wisconsin excluded from head–height calibration.

Costs are in 2020 market USD and describe the below-threshold program. They are unreported above 40 m for every scenario. For joint_without_head_sampling, joint_equal_source and joint_without_wisconsin, costs are unreported at every threshold. Blank cost fields preserve these unreported values.

### Hydrography comparison

[hydrography_comparison.csv](hydrography_comparison.csv) · [dictionary](hydrography_comparison_dictionary.csv)

hydrography_comparison.csv contains the central estimates for the three river networks compared in Table S5. These estimates use fixed structural heights and are separate from the joint-simulation medians reported elsewhere.

SWORD is the mapped reference river network. MHV_SWORD_extent is MERIT Hydro Vector restricted to the connected channel extent spanning the matched SWORD positions. MHV_full_basins includes all mapped MHV channels in the same 3,948 basins touched by SWORD.

The same 21,680 obstruction records, structural-height estimates and predicted removal costs were used in all three networks. The 208 records without native MHV channel support contributed zero modeled MHV return and remained included in costs when selected.

Recovery percentages use each network's own G_all, the gain from opening all retained obstructions relative to the all-blocked network. The two share fields are stored as fractions: below-15 m recovery divided by below-40 m recovery, and below-15 m cost divided by below-40 m cost.

### Structural-height permutations

[permutation_results.csv](permutation_results.csv) · [dictionary](permutation_results_dictionary.csv)

permutation_results.csv contains 15,000 balance-height results, with 5,000 permutations for each hydrography. Central structural heights were shuffled among obstruction positions within each river system, while network topology and channel lengths remained fixed.

hydrography and permutation_id together identify each row. The identifiers run from 0 to 4999 within each hydrography. The hydrography labels match those in hydrography_comparison.csv, which provides the observed balance heights from unshuffled heights. Within each hydrography, calculate the mean, sample standard deviation (ddof=1), minimum and maximum of the permuted balance heights. Calculate the fifth, 50th and 95th percentiles by linear interpolation at zero-based rank p * (n - 1) in the sorted values, where p is 0.05, 0.50 or 0.95 and n is the number of permutations.

For the one-sided permutation test, count permuted balance heights greater than or equal to the observed balance height, including ties. If b is this count, the permutation probability is (b + 1) / (n + 1). The observed values come from hydrography_comparison.csv.

## Data sources

The tables combine measurements and results from this study with the datasets below. Sources for individual removal-cost records, including separate cost and height documents where applicable, are given directly in `removal_cost_records.csv` through `source_reference`, `source_urls`, `source_locator` and `source_quote`.

### Satellite observations and obstruction inventories

- Surface Water Ocean Topography (SWOT). (2025). *SWOT Level 2 River Single-Pass Vector Data Product, Version D*. [doi:10.5067/SWOT-RIVERSP-D](https://doi.org/10.5067/SWOT-RIVERSP-D).
- Surface Water Ocean Topography (SWOT). (2025). *SWOT Level 2 Lake Single-Pass Vector Prior Data Product, Version D*. [doi:10.5067/SWOT-LAKESP-D](https://doi.org/10.5067/SWOT-LAKESP-D). LakeSP Observed comparisons are described in the accompanying Methods.
- He, M., et al. (2025). Deep learning and remote-sensed observations reveal global underestimation of river obstructions. [doi:10.1029/2024WR039692](https://doi.org/10.1029/2024WR039692). Source of DL-GROD obstruction records.
- Lehner, B., et al. (2024). The Global Dam Watch database of river barrier and reservoir information for large-scale applications. [doi:10.1038/s41597-024-03752-9](https://doi.org/10.1038/s41597-024-03752-9).

### River networks and attributes

- Natural Earth. [Admin 0 – Countries, 1:50 million](https://www.naturalearthdata.com/downloads/50m-cultural-vectors/50m-admin-0-countries-2/). We used the combined boundary of the 27 European Union member states to select obstructions and clip river lengths.

- Gearon, J. H., et al. (2026). *SWOT River Database (SWORD), version v17c*. Zenodo. [Dataset and variable definitions](https://zenodo.org/records/22259077). Companion description: Altenau, E. H., et al. (2021), The Surface Water and Ocean Topography (SWOT) Mission River Database (SWORD): A global river network for satellite data products, [doi:10.1029/2021WR030054](https://doi.org/10.1029/2021WR030054).
- Linke, S., et al. (2019). Global hydro-environmental sub-basin and river reach characteristics at high spatial resolution. *Scientific Data*, 6, 283. [doi:10.1038/s41597-019-0300-6](https://doi.org/10.1038/s41597-019-0300-6). RiverATLAS v1.0 attribute definitions are in the [RiverATLAS catalog](https://data.hydrosheds.org/file/technical-documentation/RiverATLAS_Catalog_v10.pdf). Road density is `rdd_mk_uav`, the upstream-watershed average in meters of road per square kilometer, attribute ID-A05.
- Yamazaki, D., et al. (2019). MERIT Hydro: A high-resolution global hydrography map based on latest topography dataset. [doi:10.1029/2019WR024873](https://doi.org/10.1029/2019WR024873).
- Lin, P., et al. (2019). Global reconstruction of naturalized river flows at 2.94 million reaches. [doi:10.1029/2019WR025287](https://doi.org/10.1029/2019WR025287). Describes the MERIT-based vector river network used in the hydrography comparison.
- Wade, J., et al. (2025). Bidirectional translations between observational and topography-based hydrographic data sets: MERIT-Basins and the SWOT River Database (SWORD). [doi:10.1029/2024WR038633](https://doi.org/10.1029/2024WR038633).

### Gauge and structural-height records

- U.S. Geological Survey. *USGS Water Data for the Nation*. [doi:10.5066/F7P55KJN](https://doi.org/10.5066/F7P55KJN). The Sumner Dam gauges supplied the water levels for 13 acquisition comparisons.

- U.S. Army Corps of Engineers. (2026). *Corps Water Management System (CWMS)*. [CWMS](https://www.hec.usace.army.mil/cwms/).
- U.S. Army Corps of Engineers. (2026). *National Inventory of Dams*.
- Michigan Department of Environment, Great Lakes, and Energy. (2021). *Michigan Dam Inventory*.
- Wisconsin Department of Natural Resources. (2021). *Wisconsin Repository of Dams*.

### Removal-cost records

- Duda, J., Johnson, R. C., Jensen, B. L., Wagner, E. J., Richards, K. B., and Wieferich, D. J. (2023). *Compilation of cost estimates for dam removal projects in the United States*. U.S. Geological Survey data release. [doi:10.5066/P9G8V371](https://doi.org/10.5066/P9G8V371).
- World Bank. (2025). World Development Indicators: [Consumer price index, FP.CPI.TOTL](https://databank.worldbank.org/metadataglossary/world-development-indicators/series/FP.CPI.TOTL), and [official exchange rate, PA.NUS.FCRF](https://databank.worldbank.org/metadataglossary/world-development-indicators/series/PA.NUS.FCRF).
- World Bank. [International Comparison Program data](https://www.worldbank.org/en/programs/icp/data). Construction price level indices for 2017 and 2021. The World Bank data identifiers are source `90`, series `1501200`, classification `PX.WL` and years `YR2017` and `YR2021`.

Additional project sources and their financial and physical qualifications accompany the individual cost records. Country price adjustments follow the source data and procedure cited in the accompanying Methods.

### Data use and source licenses

Original measurements and derived results created for this study are available
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Source datasets
and quoted source material retain their original rights and terms.

The `road_density_m_per_km2` fields in `network_obstructions.csv` and
`removal_cost_records.csv` are GRIP v4 data supplied through RiverATLAS v1.0
(`rdd_mk_uav`, attribute A05). Cite Meijer et al. (2018), *Global patterns of current
and future road infrastructure*, [doi:10.1088/1748-9326/aabd42](https://doi.org/10.1088/1748-9326/aabd42).
These fields retain the [Open Database License 1.0](https://opendatacommons.org/licenses/odbl/1-0/),
as identified in the [RiverATLAS catalog, page 53](https://wp.geog.mcgill.ca/hydrolab/files/2019/12/RiverATLAS_Catalog_v10_low_res.pdf).
