# PC-5122 · Transient warming constrained by IGCC 2025 temperature and ocean heat records

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005122/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A two-layer ensemble consistent with three historical warming windows and two ocean heat uptake rates gives 1.15–2.29 K at central doubled forcing with a pattern perturbation. The range becomes 1.28–2.22 K with a co-moving forcing sensitivity, or 1.01–2.56 K when the two forcing uncertainties vary independently.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy, and network access or a read-only local data cache. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Forster et al., Indicators of Global Climate Change 2025](https://essd.copernicus.org/articles/18/3889/2026/) and [archive releases](https://github.com/ClimateIndicator/data/releases). The pinned series are [annual_averages.csv](https://raw.githubusercontent.com/ClimateIndicator/data/0f2765dc2e96c98aebceb78fb12cd28fcfb9ac6f/data/base/global_mean_temperatures/annual_averages.csv), [earth_energy_imbalance.csv](https://raw.githubusercontent.com/ClimateIndicator/data/0f2765dc2e96c98aebceb78fb12cd28fcfb9ac6f/data/base/earth_energy_imbalance/earth_energy_imbalance.csv), [ERF_best_aggregates.csv](https://raw.githubusercontent.com/ClimateIndicator/data/0f2765dc2e96c98aebceb78fb12cd28fcfb9ac6f/data/base/effective_radiative_forcing/ERF_best_aggregates.csv), [ERF_p05_aggregates.csv](https://raw.githubusercontent.com/ClimateIndicator/data/0f2765dc2e96c98aebceb78fb12cd28fcfb9ac6f/data/base/effective_radiative_forcing/ERF_p05_aggregates.csv) and [ERF_p95_aggregates.csv](https://raw.githubusercontent.com/ClimateIndicator/data/0f2765dc2e96c98aebceb78fb12cd28fcfb9ac6f/data/base/effective_radiative_forcing/ERF_p95_aggregates.csv). Source data remain at the archive under their original terms.
* [Two-layer parameters, Appendix B.2](https://www.frbsf.org/wp-content/uploads/Simon_Dietz_Climate_dynamics_160520_to_share.pdf), [IPCC AR6 WGI Chapter 7](https://www.ipcc.ch/report/ar6/wg1/downloads/report/IPCC_AR6_WGI_Chapter_07.pdf), [historical SST patterns](https://repository.library.noaa.gov/view/noaa/52482) and [recent temperature and imbalance trends](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2026EF008356) motivate the calibration and sensitivity comparisons. For the IPCC number and trend context I used indexed publication excerpts.

Text and data CC BY 4.0. Code Apache-2.0.
