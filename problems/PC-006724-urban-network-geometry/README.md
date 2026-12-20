# PC-6724 · Shared residential access and expanding labor catchments predict opposite urban elasticities

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

In all 351 Massachusetts municipalities, a residential spanning tree plus local service length and the number of distinct recruitment links predict road and employment exponents 0.355 and 1.266 versus observed 0.381 and 1.276. After removing log population, correlations are 0.812 and 0.909. Holding out highway districts cuts log RMSE from 0.448 to 0.238 and from 0.539 to 0.234. We derive the joint inequalities and test a proximity alternative.

This is a sufficient mechanism for these outputs. Employment measures jobs supported, not productivity. Employment and recruitment links have overlapping economic content. The design is exploratory with no causal or universal claim.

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
