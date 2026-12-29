# PC-10548 · False coincidences of thermal and moisture anomaly channels

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010548/) · **Full solution**

A 39-year southern California panel compares satellite outgoing longwave radiation, airport maximum temperature and low dew point on earthquake-negative days. At equal alarm margins of 448 days per channel over 8,951 validation days, the joint counts are 84, 15 and 79 against about 22.4 from independence. Fixed earlier thresholds and calendar-year updates give the same ordering. These comparisons do not test predictive skill.

Run `python3 verify.py` with NumPy and SciPy to reproduce the thresholds, pair counts, conditional comparisons and year-block checks from [panel.csv](panel.csv). Run `python3 verify.py --raw` in a writable copy with netCDF4, cftime, curl and about 500 MB available to rebuild the panel via [prepare.py](prepare.py). The original source files are cached under their local filenames. The USGS catalogue and historical station series may be revised. The included analysis snapshot has SHA-256 `08cfaca145a31134deaa70178733b7acd437c0d79688eea418b4f301df8c5f65`. The tested package versions were NumPy 2.2.6, SciPy 1.15.3 and netCDF4 1.7.6.

### Data credits

- Interpolated OLR data provided by NOAA Physical Sciences Laboratory, Boulder, Colorado, USA. Daily mean 35° N, 117.5° W.
- NOAA National Centers for Environmental Information, 1999, Global Surface Summary of the Day, version 1.0, station 72295023174, 1981–2019. Accessed 29 December 2026.
- US Geological Survey earthquake catalogue, query in [the analysis](proof.md), accessed 29 December 2026.
- Daily maximum calculated from the eight Kp values in the [GFZ file](https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt). Geomagnetic Observatory Niemegk, GFZ Helmholtz Centre for Geosciences, CC BY 4.0. Matzka, Bronkalla, Tornow, Elger and Stolle (2021), Geomagnetic Kp index, v1.0, GFZ Data Services. See [Matzka et al. (2021), Space Weather](https://doi.org/10.1029/2020SW002641). No sunspot values are used.

Original source data retain their upstream terms.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
