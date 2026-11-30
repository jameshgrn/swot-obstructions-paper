# Fitted model parameters

Both files contain numeric parameters for applying saved fits. They contain no
serialized Python objects. The evaluator is [analysis/models.py](../../analysis/models.py).

`structural_height.json` contains the pooled head–height model's natural-log
head knots and coefficients. Heads are clamped to the fitted support before
evaluation. Reported GDW structural heights are used directly rather than replaced
by this prediction. This file provides central predictions, not prediction intervals.
The saved prediction band and validation records are in Data S1.

`removal_cost.json` contains predictor bounds, the fitted quadratic B-spline basis
and standardization, and coefficients and monotone-projection parameters for the
five fitted cost-model members. The evaluator clips predictor inputs to their
fitting bounds, uses linear end extrapolation for the spline basis, replaces the
height and discharge contributions with their saved monotone projections, averages
the five log predictions, exponentiates, and applies the country construction-price
multiplier once.

The cost predictors are ordered as follows:

| Model field | Data S1 network field | Units |
| --- | --- | --- |
| structural_height_m | structural_height_m | m |
| riveratlas_upland_skm2 | upstream_area_km2 | km² |
| riveratlas_dis_m3_pyr | mean_discharge_m3_s | m³/s |
| riveratlas_road_density | road_density_m_per_km2 | m/km² |
| riveratlas_flow_variability_ratio | riveratlas_flow_variability_ratio | dimensionless |

The physical height remains the removal-eligibility variable even if its value is
clipped inside cost prediction. The construction multiplier is supplied separately
by `construction_multiplier_central` in the network table. The resulting cost is
in 2020 market USD.
