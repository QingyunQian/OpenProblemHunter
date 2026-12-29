# PC-12982 · Occupied area and local phone contacts in Brazil

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Answer for the specified observable.** In the 99 matched municipalities the estimated elasticity of mean distinct local phone contacts with respect to urbanized area at fixed population is **−0.04135**. Doubling area predicts about **2.83% fewer contacts**. The population-only comparison favors a small negative effect under paired resampling. It is compatible with zero under some cluster and regional adjustments. For the same sample, area scaling predicts **3.389** contacts at dimension two. The measured resident-weighted proxy is **6.429**, inconsistent with that level under paired resampling. Both findings concern observed local phone degree. A separate calibration would be needed to infer the number of psychologically close ties.

## Paired data

1. The [Alencar et al. data](https://zenodo.org/records/15359949) give 2010 municipal population $N$, numbers $U$ of phone users with inferred residence, and K, the mean number of distinct contacted users in the database living in the same municipality. I use $K$ as the explicitly operational contact observable. One or more recorded calls qualifies. The [paper](https://link.springer.com/article/10.1007/s43762-026-00252-x) and [preprint](https://arxiv.org/pdf/2503.00550) describe a single operator and roughly one month in March–April 2013. The exact day limits given in the paper differ between the main text and Appendix A. This analysis uses only the released means. A resident user proxies a resident. This requires representativeness for interpretation beyond these users.
2. I match the seven-digit IBGE code to the **municipal** tab MUNICIPIOS_2021 in the [2019 IBGE urbanized areas workbook](https://geoftp.ibge.gov.br/organizacao_do_territorio/tipologias_do_territorio/areas_urbanizadas_do_brasil/2019/Tabelas/areas_por_recorte_territorial_2019.xlsx). Column E is the area $A$ in km² of dense plus less dense urbanization (C+D). This excludes separately mapped empty subdivisions (F). The [IBGE description](https://www.ibge.gov.br/apps/areas_urbanizadas/pdf/Informativo_Areas_Urbanizadas_do_Brasil_2019.pdf) and [release page](https://www.ibge.gov.br/geociencias/organizacao-do-territorio/tipologias-do-territorio/15789-areas-urbanizadas.html?edicao=35569&t=downloads) document the mapping. This is the occupied urban footprint proxy, distinct from municipal jurisdictional area and from the sum of roof surfaces. The 2015 comparison table uses urban concentrations which may span multiple municipalities. I do not assign those totals to individual municipalities.
3. All 100 codes have unique area matches and agree by normalized name. I omit Cascavel from the primary analysis. The row has population 286,142 and administrative area 2,100.8 km², but its code 2303501 identifies [Cascavel, Ceará](https://www.ibge.gov.br/cidades-e-estados/ce/cascavel.html), for which IBGE reports only 72,720 residents in 2022 and 838.115 km² in 2025. I leave this possible namesake mismatch unresolved and show the effect of restoring the row. In the retained sample $A$ runs from 18.6092 to 914.5644 km² and $K$ from 3.54 to 9.60. Restoring Cascavel as coded gives an elasticity of −0.04351 and area exponent 0.71542.

This is a cross-sectional comparison across large municipalities. The map, census and call records are at different dates. An interpretation in terms of contemporaneous density requires sufficiently persistent relative urban footprints and populations and compatible boundaries. A consistent code does not guarantee unchanged borders.

## Elasticity at matched population

Let $a=\log A$, $x=\log N$, $y=\log K$, $X=(1,x)$ and $r=a-X(X^\top X)^{-1}X^\top a$. In unweighted city OLS with an intercept, define $\beta$ as the slope of $a$ on $x$ and $\theta$ as the coefficient of $a$ in the regression of $y$ on $X,a$. Since $r$ is orthogonal to $X$ and $r^\top a=r^\top r$,

$$
 \widehat\theta=\frac{r^\top y}{r^\top r}.
$$

The code verifies this equality numerically. The standard deviation of residual log area is 0.4034. At fixed population, the elasticity in average urban density $N/A$ is $-\theta$. Thus a model with contact degree directly proportional to that density would require $\theta=-1$, far outside the measured range.

| Area and controls | Elasticity | Paired city 95% interval |
|---|---:|---:|
| Total urbanized, log population | −0.04135 | [−0.07183, −0.00862] |
| Dense only, log population | −0.04463 | [−0.08006, −0.00718] |
| Total, add squared log population | −0.04300 | [−0.07308, −0.01080] |
| Total, add region indicators to base | −0.01852 | [−0.05397, 0.02210] |
| Total, add regions and $\log(U/N)$ to base | −0.02394 | [−0.05842, 0.01510] |

Deleting one municipality at a time gives [−0.04658, −0.03674] for the base estimate. Dropping the two largest gives −0.04226. To check the role of comparability, take all 255 unordered pairs with larger population at most 1.05 times the smaller, and regress differences in log contacts on differences in log population and log area through the origin. The area coefficient is −0.04377. At ratios 1.025 and 1.10 it is −0.02394 and −0.03978. Pairs overlap, so this is a descriptive check.

**Uncertainty.** With seed 12982 the script resamples complete municipalities with replacement 5,000 times, then resamples the 27 state or federal district blocks 5,000 times. Each fit is recomputed. Intervals use empirical percentiles 2.5 and 97.5. The base block interval is [−0.12389, −0.01764]. An HC3 sandwich interval with residual degrees of freedom is [−0.07362, −0.00909]. A conventional CR1 state sandwich with $t_{26}$ gives [−0.08421, 0.00151]. A restricted wild cluster test of zero, giving independent random signs to the null residuals by state and recomputing the absolute CR1 t statistic on 9,999 draws, gives a two-sided plus-one $p=0.0072$. With region and coverage controls it gives $p=0.1052$. These approximations have different behavior with few, uneven clusters. The weak negative association in the specified comparison is clearer than its robustness to regional confounding. No causal density effect follows.

## Testing the predicted level in the same urban system

I use the [fractal-diffusion area result](https://portal.if.usp.br/grenac/sites/portal.if.usp.br.ifusp/files/Urban%20Caos.pdf) and the explicit close-contact relation before Eq. (3) of [Urban Scaling is hardwired in the human brain](https://arxiv.org/pdf/2412.14134). At $d=2$, $q-1=1-\beta$ and $n_c=1/(1-\beta)$. I estimate $\beta$ in the same municipalities, rather than inserting a value from a differently delimited system. This gives $0.70494$ with city interval [0.60151, 0.79895] and hence $\widehat n_c=3.38915$.

For a uniformly chosen resident of the pooled system, the proxy mean is $M=\sum_i N_iK_i/\sum_i N_i$. Equal weighting of municipalities gives a second estimand. If all cities have the same contact number then either weighting should reproduce it. To avoid division by a noisy quantity close to zero, test $D=M(1-\beta)-1=0$ jointly, re-estimating both factors on each resample. For $\beta<1$ its sign is the sign of $M-n_c$. All resampled area exponents here were below one.

| Weights | Mean contacts | City 95% interval for mean | $D$ | City 95% interval for $D$ | State-block 95% interval for $D$ |
|---|---:|---:|---:|---:|---:|
| Resident | 6.42880 | [5.40189, 7.33201] | 0.89687 | [0.20876, 1.47061] | [0.34622, 1.70960] |
| Municipality | 5.10667 | [4.92808, 5.30758] | 0.50677 | [0.02472, 1.01027] | [0.03576, 1.30998] |

The raw city mean looks close to five if the external $\beta=0.80$ is used. The mismatch appears when measured in this same sample. The marginal slope of $\log K$ on $\log N$ is itself 0.20479 [0.18396, 0.22183]. Thus a near-zero conditional area elasticity would still fall short of a city-independent contact count.

## A second map at the call date

To check the time mismatch I also use [MapBiomas Brazil annual urbanization](https://brasil.mapbiomas.org/iniciativas-e-produtos/cobertura-e-uso-da-terra/areas-urbanizadas/urbanizacao-anual/), [Collection 11 national municipal statistics](https://brasil.mapbiomas.org/downloads/estatisticas/) under CC BY 4.0. In the [30 m coverage workbook](https://drive.google.com/uc?id=1otOqymHuixvkRGVl65zTTNyfaHo46Gqk&export=download) I sum class 24 urban hectares over biomes within each geocode and divide by 100 for km². I keep the 99 municipalities and the same 2010 census denominator. No administrative-area substitution is made.

| MapBiomas year | Area slope | Contact elasticity | Elasticity adjusted for region and $\log(U/N)$ | Predicted contacts |
|---|---:|---:|---:|---:|
| 2010, census year | 0.73556 | −0.05331 | −0.02870 | 3.78164 |
| 2013, phone year | 0.72403 | −0.05185 | −0.02828 | 3.62355 |
| 2019, IBGE map year | 0.70764 | −0.04959 | −0.02745 | 3.42045 |

With the 2013 map the base paired city interval is [−0.08275, −0.02035] and the state CR1 interval is [−0.09780, −0.00591]. The adjusted city interval is [−0.06323, 0.00942]. The resident-weighted discrepancy $D=0.77417$ has city interval [0.01034, 1.41111], only marginally excluding zero. For equal weighting of cities the discrepancy is 0.40930 with interval [−0.13754, 0.95561]. Thus the small negative population-matched association survives an alternative mask and year, while support for a level discrepancy depends on the weighting and map. The maps reuse the same phone observations and do not constitute independent samples.

**What the comparison measures.** Occasional calls count, close contacts outside the carrier or city can be missed and intensity or reciprocity is unavailable. If true close degree were a constant multiple $sK$ of the measured degree, the elasticity would be unchanged and $s=0.52718$ would reconcile the resident-weighted level. No measurement here fixes that conversion. If $s$ varies systematically with urban area even the elasticity can differ. This is why the direct finding concerns the specified call-detail observable, as allowed by the question. It does not exclude a fixed cognitive inner circle. The intervals condition on the chosen proxies and selected set of large cities.

**Increment.** The phone study documented size scaling. Here independent occupied-area data supply the residual variation and the same-sample test of the predicted count. A separate PC-6118 analysis of the phone release concerns GDP and individual degree distributions. No GDP, trips or fitted output law enter this test.
