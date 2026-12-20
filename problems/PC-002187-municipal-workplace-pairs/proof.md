# An out-of-year commuter-flow test of workplace pair scaling in 182 Massachusetts municipalities

Qingyun Qian and Huai-Ming Yu

## A count with observable ground truth

One city is one active Massachusetts county subdivision in the Census subcounty estimates (summary level 061). Use the entire system for accounting, including work trips crossing the analysis threshold. Count only primary jobs whose home and work are both in Massachusetts. One opportunity means an unordered pair of different such jobs assigned to the same workplace census block. No time-use, individual encounter or wage data are inferred. This output is meaningful for testing a spatial opportunity model even if most pairs never meet. It depends strongly on spatial resolution.

N is the resident population in 2022. For the target year let $J_b$ be released workplace totals. The test statistic is $Y=\sum_b D(J_b)$ with $D(j)=j(j-1)/2$. This target uses no estimated probability. The 2021 inputs below do not use the 2022 OD table, including for stayer geography. There is no target-year fit of either levels or coefficients.

## Interaction and transport

Let $H$ count employed residents in scope, $O$ their outflow to other municipalities and $I$ outside workers commuting in, all from 2021. Thus $A=H-O$ stay and $W=A+I$ work here. Let $a_b$ denote those stayers by work block. Set

$$ C=\frac{\sum_b D(a_b)}{D(A)}. $$

Under exchangeable independent block draws with probabilities $p_b$, the stayer U-statistic is unbiased conditional on $A\ge2$ for $\sum p_b^2$, by averaging indicators over distinct draws. Assume that geography extends to all jobs and persists one year. In particular the rule includes incoming-incoming and incoming-local pairs. Freeze job counts at lagged values. With transport switched off, keep every resident job at home and use that city's same local geography. Hence

$$ \widehat Y_0=C D(H), \qquad \widehat Y_1=C D(W). $$

This is a mean-field counterfactual with no capacity constraint. It conserves the statewide count since total $O$ equals total $I$. It deliberately leaves job relocation effects on geography out. A direct diagnostic for heterogeneous sorting would compare three collision probabilities stratified by the origins of each pair. The iid rule predicts equality. Unbiasedness under this benchmark does not imply unbiased log outputs or independence of adjacent Census releases.

Define $s(u)=\mathrm{Cov}(\log N,\log u)/\mathrm{Var}(\log N)$ across cities with equal weights, natural logs. For either specification, $s(\widehat Y)=s(C)+s(D(\mathrm{stock}))$ exactly. The second term is $2s(\mathrm{stock})+s(1-1/\mathrm{stock})$. This derives the effective exponent from the rule without fitting anything to observed pairs. A constant probability and proportional employment would give approximately two, here two large empirical departures nearly cancel.

## Out-of-year test

| Minimum N | cities | spatial | home pairs | work pairs | isolated | connected | observed | log RMSE isolated / connected |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|10000|182|−.429|1.936|2.416|1.507|1.988|1.985|1.164 / .339|
|5000|251|−.390|2.003|2.419|1.613|2.029|2.000|1.276 / .352|
|20000|96|−.464|1.902|2.062|1.437|1.597|1.633|.997 / .315|

No zero-value exclusions at any cut. Removing the largest municipality gives 1.509, 1.972 and 1.978 in the primary sample. For a paired sensitivity calculation resample the 182 rows together 2000 times with replacement. Ranks 50 and 1950 of connected minus observed are −.068 and .068, versus −.682 and −.273 for isolated minus observed. RMSE differences span −.953 to −.700 at those ranks. These measure leverage of city composition, not sampling errors for the Census or confidence limits under network dependence. The two input systems measure jobs and residents separately, but the job years can share workers, employers, imputation and disclosure protection. A persistence forecast using last year's full block totals would be an interesting competitor for forecasting alone. It would not isolate the role of the transport term. No extrapolation to functional metro areas is assumed.

## Rebuild

Save the linked files under their original names except the population file as population.csv. In that directory run python3 build.py with pandas (tested on 3.0.2), then python3 verify.py. Use a fresh directory to compare rebuilt cities.csv with the included one. Fields H,O,I are counts as above, P is the stayer pair numerator and Y the separately tabulated next-year output. Amesbury, Methuen, Easthampton and Watertown had different numeric codes in the block crosswalk and the population file. build.py matches those four by name and county and rejects unmatched job locations. SHA-256 of downloaded inputs, since releases can be revised

~~~text
08011fb10d340ac679ff10faddec376ba3245318263cf789335cdc4aba73239c  ma_od_main_JT01_2021.csv.gz
d7460d7253ad0e36289d3ca6eb866c660870d4b563b9091c5ea38b2804ddfd1c  ma_od_main_JT01_2022.csv.gz
f6ae976baf392757e85016cc6075eb1b80430dbe68f0d2b05c3f5f42278efacb  ma_xwalk.csv.gz
8ae4cc06a7bf9a7ee9bfc7df21c54e209ce483158fa046e1e4184b139c2d166b  population.csv
~~~

## Sources

- [PC-2187](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2187)
- [Census LODES 8 documentation](https://lehd.ces.census.gov/data/lodes/LODES8/LODESTechDoc8.5.pdf), [crosswalk](https://lehd.ces.census.gov/data/lodes/LODES8/ma/ma_xwalk.csv.gz), [JT01 2021](https://lehd.ces.census.gov/data/lodes/LODES8/ma/od/ma_od_main_JT01_2021.csv.gz), [JT01 2022](https://lehd.ces.census.gov/data/lodes/LODES8/ma/od/ma_od_main_JT01_2022.csv.gz)
- [Census subcounty estimates, vintage 2023](https://www2.census.gov/programs-surveys/popest/datasets/2020-2023/cities/totals/sub-est2023_25.csv)
- [Spatial scaling background](https://arxiv.org/abs/2111.08365), [multi-city modeling](https://arxiv.org/abs/2602.13038), [commuting and wealth](https://www.nature.com/articles/s41598-021-02327-7), [boundary sensitivity](https://pmc.ncbi.nlm.nih.gov/articles/PMC4277074/)
