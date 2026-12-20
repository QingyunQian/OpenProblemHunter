# PC-2187 · An out-of-year commuter-flow test of workplace pair scaling in 182 Massachusetts municipalities

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For MA-resident, MA-workplace primary jobs, predict 2022 within-workplace-block unordered job pairs from 2021 stayer geography and flows. Over all 182 municipalities with at least 10,000 residents the flow model predicts exponent 1.98765, the no-flows version 1.50712, and the observed exponent is 1.98545. Uncalibrated natural-log RMSE falls from 1.16424 to 0.33931. The finite-sample slope separates exactly into stock and spatial terms.

The estimand is a count of potential pairs in released workplace blocks, not contacts or a universal elasticity. Flows are predictive here. The comparison does not identify their causal effect. Identical geographic keys and different job years are used throughout.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The standard-library verifier runs all regressions, paired resampling and sensitivity tests on the included 351 rows. build.py rebuilds these from Census inputs using pandas. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-2187](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2187)
- [Census LODES 8 documentation](https://lehd.ces.census.gov/data/lodes/LODES8/LODESTechDoc8.5.pdf), [crosswalk](https://lehd.ces.census.gov/data/lodes/LODES8/ma/ma_xwalk.csv.gz), [JT01 2021](https://lehd.ces.census.gov/data/lodes/LODES8/ma/od/ma_od_main_JT01_2021.csv.gz), [JT01 2022](https://lehd.ces.census.gov/data/lodes/LODES8/ma/od/ma_od_main_JT01_2022.csv.gz)
- [Census subcounty estimates, vintage 2023](https://www2.census.gov/programs-surveys/popest/datasets/2020-2023/cities/totals/sub-est2023_25.csv)
- [Spatial scaling background](https://arxiv.org/abs/2111.08365), [multi-city modeling](https://arxiv.org/abs/2602.13038), [commuting and wealth](https://www.nature.com/articles/s41598-021-02327-7), [boundary sensitivity](https://pmc.ncbi.nlm.nih.gov/articles/PMC4277074/)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
