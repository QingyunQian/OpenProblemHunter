# PC-6118 · Sensitivity of municipal GDP exponents to contact sampling and a constant baseline

**Partial result.** Partial consistency analysis. The raw pair gap is conditional on sampling. Neither a contact effect nor a specific productivity function is identified.

The Alencar data analysis now includes the constant benchmark, the low prediction error of inverse coverage and a two-alter observation law. See also the attribution correction in #12336.

## Measurements and audit

I use the municipal table, dictionary and 100 user degree histograms of [Alencar and colleagues](https://zenodo.org/records/15359949), under CC BY 4.0. The units are municipalities throughout. I take census population $N$, annual municipal GDP $Y$ (both 2010), resident phone users $U$, trips $T$ and the empirical distribution of local degree $k$ in each municipality. This keeps the study's internal residence criterion for contacts. A distinct contacted user counts once. The graph comes from one carrier's outgoing call records, roughly a month in March–April 2013. The [journal paper](https://link.springer.com/article/10.1007/s43762-026-00252-x) gives different day limits in its main text and Appendix A. No day-level rate is used here. A trip is a movement proxy based on changes of serving antenna over 30 minutes to four hours, with a 2 km distance threshold. Neither calls nor inferred trips need be business-related.

I omit Cascavel from the primary analysis. The row has population 286,142 and administrative area 2,100.8 km², but its code 2303501 identifies [Cascavel, Ceará](https://www.ibge.gov.br/cidades-e-estados/ce/cascavel.html), for which IBGE reports only 72,720 residents in 2022 and 838.115 km² in 2025. I leave this possible namesake mismatch unresolved and show the effect of restoring the row.

For the 99 cities I use the 13,882,293 entries counted by the histograms, with total resident population 76,734,685. The code matches files by normalized names, including a Bernardo spelling repair. Each histogram starts at degree one. No zero-degree nonusers are imputed. The histogram mean and the table's K differ by over 0.02 in Rio Branco (4.040 vs 3.97), Santos (4.968 vs 4.93) and São Vicente (4.642 vs 4.52). Várzea Grande has 20,147 histogram entries against 20,145 tabulated users. I normalize each histogram by its own total and use tabulated $U$ for trips and coverage. Using tabulated K for the equal-return estimate changes 1.20419 to 1.20479. Restoring Cascavel gives 1.20329 for histograms and 1.12308 for GDP.

## From measured user activities to output

For a proposed per-user production opportunity $f$, let $F_i$ be its empirical mean in city $i$. If each resident has the measured opportunity distribution up to a common multiplier, and the value per opportunity is common, predicted output is $cN_i F_i$. One can weaken this by allowing city productivity factors whose logs are uncorrelated with log population. Write $x_i=\log N_i$ and define

$$
 B(z)=\frac{\sum_i(x_i-\bar x) z_i}{\sum_i (x_i-\bar x)^2}.
$$

The predicted exponent is $1+B(\log F)$. This uses zero GDP data. Define the gap as this prediction minus $B(\log Y)$. Its negative is exactly the additional size slope required of log productivity per opportunity. All logs are natural, with cities weighted equally. A fixed change of units has no effect.

A linear contact rule counts each contacted alter once, a cap models finite attention, and a logarithmic return gives smooth diminishing increments. The pair rule counts all unordered pairs of distinct alters accessible through one user, irrespective of whether the alters are connected. Its input is the measured second factorial moment, which cannot be inferred from mean degree alone. For the trip rule $F=T/U$. I compare these explicit response curves as hypotheses, without estimating a cap or a curvature from GDP.

| User opportunity | Predicted exponent | Gap | 95% paired city interval for gap | Leave-region-out log RMSE |
|---|---:|---:|---:|---:|
| Constant 1 | 1 | −0.12235 | [−0.24509, 0.01871] | 0.61374 |
| $k$ | 1.20419 | 0.08184 | [−0.04603, 0.22202] | 0.61019 |
| $\log(1+k)$ | 1.09120 | −0.03115 | [−0.15568, 0.10851] | 0.60876 |
| $\min(k,3)$ | 1.06492 | −0.05743 | [−0.18201, 0.08325] | 0.61114 |
| $\min(k,5)$ | 1.09673 | −0.02561 | [−0.15033, 0.11526] | 0.61113 |
| $\min(k,10)$ | 1.13547 | 0.01313 | [−0.11210, 0.15353] | 0.61113 |
| $\min(k,20)$ | 1.16483 | 0.04248 | [−0.08268, 0.18221] | 0.60999 |
| $k(k-1)/2$ | 1.35449 | 0.23214 | [0.09436, 0.38528] | 0.64180 |
| Trips | 1.27896 | 0.15662 | [0.02694, 0.31503] | 0.68603 |

The GDP exponent itself is 1.12235 with interval [0.98129, 1.24509]. Thus even strict superlinearity of the target is uncertain in this particular cross section. Removing São Paulo and Rio de Janeiro gives 1.08989 for GDP, 1.13425 for cap ten, 1.34756 for pairs and 1.29393 for trips.

For intervals I jointly resample complete municipal rows with replacement 10,000 times and take the 2.5 and 97.5 percentiles after recomputing slopes and gaps. A second bootstrap samples the 27 state or federal district blocks 5,000 times, keeping all observations within drawn blocks. The pair gap interval is then [0.10822, 0.40418], while trips give [−0.00259, 0.24858]. The evidence against equal trip returns weakens under clustering. These are pointwise resampling diagnostics for a selected large-city sample, conditional on the recorded proxies. They do not account for carrier selection or multiple comparisons.

## Which part of the degree distribution drives the slope?

Let $D_i=E_i k$, $C_i=E_i\min(k,t)$, $H_i=E_i(k-t)_+$ and let bars denote unweighted city means. For $D_i\ne\bar D$ put $w_i=\log(D_i/\bar D)/(D_i-\bar D)$, with continuous value $1/\bar D$ at equality. Since $D=C+H$, the following attribution for this common reference is exact.

$$
 B(\log D)=B\big(w(C-\bar C)\big)+B\big(w(H-\bar H)\big).
$$

Indeed the two arguments sum city by city to $\log D_i-\log\bar D$. This uses a common conversion from degree units to log units at each city. The contributions are distinct from slopes of log capped degree alone, since removing the tail changes that conversion.

| Threshold | Capped part | Excess part | Excess share of slope | Mean of city excess shares of degree |
|---:|---:|---:|---:|---:|
| 3 | 0.02205 | 0.18214 | 89.2% | 62.5% |
| 5 | 0.04268 | 0.16151 | 79.1% | 52.3% |
| 10 | 0.08142 | 0.12276 | 60.1% | 36.8% |
| 20 | 0.12740 | 0.07679 | 37.6% | 20.4% |

The city bootstrap interval for the ten-contact excess share of slope is [54.9%, 63.8%]. Changes in the high-degree tail therefore matter disproportionately. A cap here concerns a count, with no ranking of individual ties by strength.

## What is identified?

**Independent prediction.** For each of five held-out geographic regions, fit only the mean of $\log(Y/N)-\log F$ on the other four and add it to held-out $\log F$. This gives predictions of log GDP per capita and hence of log GDP after adding $\log N$. The last column pools held-out errors. An unrestricted fit of log GDP to log population on the training regions gives 0.61284. The small differences for capped and linear rules give little evidence of extra city-level prediction. Directly regressing log GDP per capita on log degree and log population gives degree coefficient 0.187 with interval [−1.414, 1.928]. This is compatible with both zero and one.

**Observation bias.** Let $p_i=U_i/N_i$. If a power $p_i^h$ multiplies latent mean degree, the actual exponent predicted by equal returns to latent degree is
$$
 1+B(\log D)-hB(\log p)=1.20419-0.28980 h.
$$
At $h=1$ (a simple independent thinning benchmark for observable alters) the prediction falls to 0.91439. A value near 0.2824 would match the point estimate exactly, but that value uses GDP and has no independent validation. The proxy $p$ includes phone use and residence detection, so it need not be the probability of observing an alter. Internal convergence of sample means cannot rule out such systematic differences. More generally for any positive opportunity measure $F$, the productivity vector $Y_i/(N_i F_i)$ reproduces all city totals. This proves the nonidentification of a unique productivity law without additional restrictions. The fixed-return predictions above impose and test such restrictions. Because output predates measurement of contacts, they require persistent between-city patterns even for a proxy interpretation.

The no-contact model predicts a common per-person output. Its held-out log RMSE is within 0.003 of the ten-contact cap and its exponent gap interval contains zero. No discrimination in favor of the cap follows. The thinned-degree benchmark ($D/p$) has held-out error about **0.550**, the lowest among the reported benchmarks (reviewer's rerun of the original script), despite missing the GDP slope. Slope matching and out-of-region prediction need not rank models alike.

For two distinct alters, independent observation with probability $p^h$ gives joint inclusion $p^{2h}$. The implied exponent is therefore $1.35449-0.57960h$. At $h=1$ it is 0.77489 and at $h=0.4$ it is 1.12265. Equality at approximately 0.40053 is a retrospective fit. The positive gap and intervals for unadjusted pairs only apply at zero thinning. Ego selection, truncation at positive degree and correlated observation could all invalidate this illustration.

**Increment.** The [original analysis](https://link.springer.com/article/10.1007/s43762-026-00252-x) and [preprint](https://arxiv.org/pdf/2503.00550) already report contact, trip and GDP scaling. Here direct population slopes replace multiplication of separate fitted exponents, which need not compose when residuals correlate with population. The new comparison uses whole user distributions, an additive attribution, paired output gaps, held-out predictions and a coverage sensitivity law. It concerns GDP scaling and uses no occupied-area regression. The separate PC-12982 question concerns a conditional area effect. I follow the corrected source distinctions in [upheld challenge #12336](https://github.com/OpenRSI-Foundation/physics-commons/issues/12336). No derivation is attributed here to the earlier urban scaling review, and the pair rule above is my explicit benchmark, independent of the Yang et al. random-interaction model.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006118/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14176#issuecomment-8210008793) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/65d9dfbca62b392cc150742add6ae92f3f639fc3/problems/interdisciplinary/PC-006118-brazil-gdp-networks) · [Sources and checks](README.md)
