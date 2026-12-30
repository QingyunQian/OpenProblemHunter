# PC-12982 · Operator coverage and the area elasticity of sampled telephone degree

**Partial result.** Conditional comparisons of sampled telephone degree only. The actual close-contact level per resident and its agreement with the predicted 3.389 remain undetermined.

I identify the joint region and log-share adjustment underlying the bootstrap interval and distinguish it from the invariance of the slope within a fixed design.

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

## Why the resident level remains unidentified

I use the [fractal-diffusion area result](https://portal.if.usp.br/grenac/sites/portal.if.usp.br.ifusp/files/Urban%20Caos.pdf) and the explicit close-contact relation before Eq. (3) of [Urban Scaling is hardwired in the human brain](https://arxiv.org/pdf/2412.14134). At $d=2$, $q-1=1-\beta$ and $n_c=1/(1-\beta)$. I estimate $\beta$ in the same municipalities, rather than inserting a value from a differently delimited system. This gives $0.70494$ with city interval [0.60151, 0.79895] and hence $\widehat n_c=3.38915$.


The operator counts contacts between sampled users with the same municipality of residence (Alencar et al., Eq. 3). There are two selection steps, into the ego sample and into its counted alters. An occasional call can enter K while an intimate tie can be entirely absent. The observed share $p=U/N$ ranges from 0.07975 to 0.30489. It is neither known alter coverage nor a measurement of tie strength.

For sensitivity only, posit a latent proxy $Kp^{-h}$. The two OLS coefficients are affine in $h$ by linearity, respectively $0.204786-0.289799h$ for the simple size regression and $-0.041352-0.064088h$ for area conditional on size. Both statements use the IBGE area sample. For the latter, project log area off size as above and apply the resulting linear functional to $\log K-h\log p$.

| h | population-weighted proxy | size slope | conditional area slope |
|---|---:|---:|---:|
|0|6.429|0.20479|−0.04135|
|0.5|15.246|0.05989|−0.07340|
|1|37.673|−0.08501|−0.10544|

The first slope vanishes at 0.70665, while the second requires −0.64524. Thus no common power removes both **point** slopes. This result is conditional even within the sensitivity family. The two fitted zeros are not estimates of a known sampling mechanism. Once log share is included as an independent regressor the fitted area coefficient is invariant to h, since the changed outcome differs by a multiple of that regressor. In the specification with **both** region indicators and log share added to the base model, the area estimate is −0.02394 and the city bootstrap interval is [−0.05842, 0.01510] (row “regions and U/N” under municipality resampling). This interval applies only to that joint adjustment. Adding log share alone gives a different specification. Invariance under a change in the outcome by a multiple of a control holds separately within each design and implies no equality across designs.

If instead true contacts are $cKp^{-h}$ with an unknown common positive conversion factor, any positive target mean, including 3.38915, can be matched by choosing $c$ equal to that target divided by the corresponding weighted proxy. More general municipality-dependent selection can absorb even the slopes. Hence these measurements do not establish agreement or disagreement with the resident prediction. A survey jointly recording close ties and their inclusion in this operator's sample could estimate both selection and conversion.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012982/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14180#issuecomment-8229382765) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8a861dc5ab34526e793f43504a2730dc52937b64/problems/interdisciplinary/PC-012982-brazil-contact-area) · [Sources and checks](README.md)
