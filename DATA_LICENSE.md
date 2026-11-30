# Data license and attribution

The original measurements, fitted model parameters and derived analysis results
created for this study are made available under the
[Creative Commons Attribution 4.0 International license (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
The [legal code](https://creativecommons.org/licenses/by/4.0/legalcode) defines the license terms.

Credit the study authors, cite this repository's archived version when available,
retain the source references, and indicate any changes you make.

Source datasets and quoted source material retain their original rights and
terms. This license does not grant additional rights over third-party material.
Dataset references appear in [the Data S1 README](data/Data_S1/README.md#data-sources).
Individual cost and height sources are identified in
[removal_cost_records.csv](data/Data_S1/removal_cost_records.csv).

The `road_density_m_per_km2` columns in `network_obstructions.csv` and
`removal_cost_records.csv`, and the corresponding `riveratlas_road_density` field
in `source/models/inputs/cost_fit.csv`, are GRIP v4 road-density data supplied through
RiverATLAS v1.0 (`rdd_mk_uav`, attribute A05). Their source is Meijer et al. (2018),
*Global patterns of current and future road infrastructure*,
[doi:10.1088/1748-9326/aabd42](https://doi.org/10.1088/1748-9326/aabd42).
These columns retain the
[Open Data Commons Open Database License 1.0](https://opendatacommons.org/licenses/odbl/1-0/),
as specified in the [RiverATLAS catalog, page 53](https://wp.geog.mcgill.ca/hydrolab/files/2019/12/RiverATLAS_Catalog_v10_low_res.pdf).
The [HydroATLAS technical documentation, section 4.1](https://data.hydrosheds.org/file/technical-documentation/HydroATLAS_TechDoc_v10.pdf)
explains the component-column licenses.

The Python code and repository documentation are covered by [the MIT license](LICENSE).
