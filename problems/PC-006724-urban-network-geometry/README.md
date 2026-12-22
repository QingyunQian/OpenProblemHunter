# PC-6724 · District-held-out comparisons for Massachusetts local roads and employment

Across 351 municipalities, held-out log RMSE for employment is 0.23355 with observed links versus 0.23108 with 2021 LODES job totals. Twenty-four margin-preserving pairing shuffles give a mean of 0.23311. With fitted residual coefficients, the area and block-count proxy predicts local road mileage at 0.25209 versus 0.26027 for the tree. The ordering changes under a unit-slope restriction.

Partial descriptive comparison. These data do not distinguish recruitment opportunities from realized jobs, or residential access from the delineation of census blocks.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Recompute elasticities, residual tests and district holdouts from joint.csv. geo.py rebuilds the spatial network statistics with NumPy, SciPy and pandas. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-6724](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6724)
- [MassDOT Chapter 90](https://www.mass.gov/info-details/chapter-90-apportionment), [FY27 municipal inputs](https://www.mass.gov/files/csv/2026-02/dot-hwy-fy27-ch90-300m-apportionment.csv)
- [Census JT01 2021](https://lehd.ces.census.gov/data/lodes/LODES8/ma/od/ma_od_main_JT01_2021.csv.gz), [block locations](https://lehd.ces.census.gov/data/lodes/LODES8/ma/ma_xwalk.csv.gz), [LODES definitions](https://lehd.ces.census.gov/data/lodes/LODES8/LODESTechDoc8.5.pdf)
- [Urban scaling](https://doi.org/10.1073/pnas.0610172104), [spatial road building and interaction](https://www.nature.com/articles/s41467-017-01882-w), [geometry and scaling](https://arxiv.org/abs/1908.07470)

Original text and data under CC BY 4.0. Original code under Apache-2.0.

### Additional sources for the revision

[US Census Bureau 2021 Gazetteer, county subdivisions](https://www.census.gov/geographies/reference-files/time-series/geo/gazetteer-files.2021.html)
