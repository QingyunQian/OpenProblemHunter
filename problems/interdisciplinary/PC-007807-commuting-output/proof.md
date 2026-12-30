# PC-7807 · Boundary sensitivity of the British commuting intervention

**Partial result.** One London unit and local authorities elsewhere, with fixed residence and calibrated production. A full functional urban-area crosswalk remains open.

Existing work models spatial interactions, predictive commuter inputs and commuting equilibrium. This calculation combines measured bilateral worker conservation with independent production restrictions and endogenous destination sorting, then tests baseline and paired uncertainties for the exponent and district-level changes. The revision distinguishes two orders of aggregation, reconserves labor and refits each uncertainty comparison.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Reaggregating before intervention

Combining London's 32 rows into a single workplace and residence unit gives 347 observations. My preferred comparison on this geography is **1.06317 to 1.02187**. All other authorities keep their administrative boundaries. Internal London commuting is permitted. Holding the group's observed output $Y_C$ fixed at baseline and recalibrating a single productivity constant, its counterfactual is
$$
Y_C'=\left(\sum_C Y_j\right)\left(\frac{\sum_C R_j}{\sum_C L_j}\right)^\gamma.
$$
Within-London flows appear in both labor totals. Their endpoints need no reassignment under this intervention. This is an aggregate production model, with no claim that it recovers heterogeneous workplace-level effects within London. Fit the same two regressions and recompute all influences at the new geographic scale, retaining London as a regional cluster. The table gives 95% half-widths using HC1 and regional clustering, respectively. The paired estimates difference the two influence vectors before computing either uncertainty.

| unit and order | shift | baseline HC1 | baseline clustered | paired HC1 | paired clustered |
|---|---:|---:|---:|---:|---:|
| merge then intervene | −.04130 | .05661 | .08190 | .01708 | .01407 |
| intervene then merge | −.04907 | .05661 | .08190 | .01986 | .01938 |
| original districts | −.08666 | .13250 | .22099 | .09367 | .07573 |

Summing the individual counterfactuals instead forces even intra-London commuters back to their own boroughs and preserves borough productivity heterogeneity. It changes the estimand. With London aggregated first, the shift is smaller than either baseline half-width but larger than either paired half-width. District magnitude and paired HC1 interpretation thus depend on the boundary choice. These reference intervals omit production-parameter uncertainty and have few clusters. No functional-boundary result for all British cities follows. The remaining district calculations are comparisons.

## Data and units

In the original district comparison use administrative workplace and residence districts as the city unit, including the hinterland districts of the same system. The boundaries are the published 2011 commuting zones at local-authority level, **not** functional urban areas formed by absorbing suburbs until journeys are internal. This is especially important in London. Results for its districts concern separation within the metropolis. I report systems with and without London and stratify by resident population. This is a specific British answer, not a universal coefficient.

The [2011 commuting workbook](https://data.london.gov.uk/download/29jjq/04761f51-f805-4153-8570-b559a745c960/place-residence-place-work-local-authorities-uk-2011.xlsx) has 404 UK residence rows and 30,008,634 workers. Use sheet 3 and check every row total including the four special columns. Restrict the intervention to Great Britain, for which a consistent crosswalk is possible. In the [ONS local-authority GVA(I) workbook](https://www.ons.gov.uk/file?uri=/economy/grossvalueaddedgva/datasets/regionalgvaibylocalauthorityintheuk/1997to2015/regionalgvaibylainuk.xls) use the 2011 column of Population and Total GVA, aggregating Westminster with the City of London, and Cornwall with the Isles of Scilly. Two spelling aliases are required for the Vale of Glamorgan and Na h-Eileanan Siar. This yields 378 distinct matched districts, population 61,470,827 and nominal workplace gross value added £1,392,222 million. These experimental ONS figures include apportionment from larger geographies, in part using fixed shares. Administrative output allocation can therefore be a source of systematic error. The census is a snapshot proxy for the workforce producing annual GVA. It does not measure hours, skills or every job.

The specified-workplace British matrix totals 23,635,772 workers, 10,987,788 of whom cross district boundaries. Also included are 3,054,647 home workers, 2,407,220 mobile workers and 6,215 workers from Northern Ireland. The data are public aggregates. No individual-level identification is needed.

## What the intervention holds fixed

This is a short-run **workplace** output calculation. In the observed system let $F_{ij}$ be the 2011 count of residents of British district $i$ with a specified workplace in British district $j$. Put $m_i=\sum_jF_{ij}$ and $b_i$ equal to home workers, workers without a fixed workplace allocated to their residence, and Northern Ireland residents working there. The latter flows are held fixed. Offshore and foreign workplaces are outside the measured domestic workplace network. Define

$$
 L_j=b_j+\sum_i F_{ij},\qquad R_j=b_j+m_j .
$$

The intervention requires workers in the measured network to work in their home district, leaving residence, participation and other inputs fixed. $\sum R_j=\sum L_j$. This does not require the economy to absorb workers at unchanged wages.

For workplace employment $\ell_j$, use a constant private labor elasticity $\alpha$ at fixed capital. Let local effective density be proportional to $\ell_j$ within a fixed jurisdiction and give it a productivity elasticity $\delta$. With competitive private marginal-product pay and price normalized into $A_j$ this implies

$$
 Y_j(\ell_j)=A_j\ell_j^{\gamma}, \qquad
 w_j(\ell_j)=\alpha A_j\ell_j^{\gamma-1},\qquad
 \gamma=\alpha+\delta .
$$

The externality enters productivity and is taken as given by an individual firm. $A_j=Y_j/L_j^\gamma$ is the district's observed level after netting out the assumed labor response. The multiplier used below is independent of its fitted value. I take $\alpha=0.610124766826630$ from the [UK 2011 labor share, Penn World Table via FRED](https://fred.stlouisfed.org/data/LABSHPGBA156NRUG), and $\delta=0.04$ from the economy-wide agglomeration elasticity benchmark in the [Department for Transport review](https://assets.publishing.service.gov.uk/media/6706522a3b919067bb482e7e/dft-agglomeration-transport-appraisal-new-developments-research-directions.pdf). Treating national labor share as the local Cobb–Douglas share and local workforce as the changing part of accessible density are transfer assumptions. The transport review concerns effective access, which can also include other places. I test zero local externality and different total responses.

### Reverse influence of economic activity

Here is an explicit equilibrium supporting the comparison. For any $\eta>0$, destination choice probabilities for residents in the network are proportional across $j$ to

$$
 a_{ij}w_j(\ell_j)^\eta s^{\mathbf 1_{i\ne j}},\qquad
 a_{ij}=\frac{F_{ij}/m_i}{w_j(L_j)^\eta},\qquad 0\le s\le 1,
$$

where the within-district factor is one even at zero. The equilibrium conditions are $\ell_j=b_j+\sum_i m_i p_{ij}(\ell,s)$. Low attractiveness or friction can offset high wages, and output productivity can attract commuters. Bilateral weights are nuisance terms recovered from observed flows, without requiring those flows to be exogenous. All diagonal and background counts are positive. The map on the compact set $\ell\ge b$, $\sum\ell=\sum L$ is continuous and maps that set to itself, so a fixed point exists. At $\gamma<1$ it is unique. Otherwise choose a destination whose ratio of employment in the second candidate to the first is maximal and exceeds one. Its relative wage falls at least as much as any other, so its probability in every row weakly decreases, contradicting the employment increase.

At $s=1$ the measured matrix is reproduced. At $s=0$ only the diagonal remains. Hence even with endogenous sorting the full intervention has the same answer for **every** $\eta$,

$$
 Y_j^0=Y_j(R_j/L_j)^\gamma.
$$

This invariance only covers the specified endpoints. It does not identify a taste elasticity or the effect of a small travel-cost change. More generally, without structure, any employment exponent $g$ could reproduce observed output by replacing $A_j$ with $Y_j/L_j^g$ and readjusting the attractiveness terms. The external production restrictions are doing real work. No claim of a model-free causal estimate is warranted.

## Fit and uncertainty

Fit $E[Y\mid N]=cN^\beta$ by Poisson pseudo-maximum likelihood (PPML) on **output per resident**. This targets an arithmetic mean, and the division by $N$ gives districts of different population comparable scale in the estimating equations. It does not assume a Poisson distribution. With $b_i=Y_i/N_i$ in this paragraph only, $x_i=\log N_i-\overline{\log N}$, $X_i=(1,x_i)^T$, fit $\mu_i=\exp(\theta^T X_i)$ by $\sum_i X_i(b_i-\mu_i)=0$. Then $\beta=1+\theta_2$. For the slope, equate the $x$ average under weights $b_i$ with that under $\exp(\theta_2x_i)$. The latter increases strictly from minimum to maximum by the positive weighted variance, so every sample here has a unique root. Use $e_i=\log[b_i/\mu_i]$ for deviation. Refitting both normalization and slope after removal gives
$$
 \Delta e_i=\gamma\log(R_i/L_i)-X_i^T(\theta^0-\theta).
$$
The intervention is applied to the full system before restricting to any subsample.

For $n$ districts use influence vectors $v_i=(\sum_j\mu_j X_jX_j^T)^{-1}X_i(b_i-\mu_i)$. With $z_i$ their slope coordinates, take the heteroskedasticity-robust (HC1) 95% half-width $H=t_{.975,n-2}\sqrt{n\sum z_i^2/(n-2)}$. For a log fitted mean at $X$, replace $z_i$ by $X^T v_i$. As a sensitivity to spatial dependence aggregate the influences by the census region or constituent nation group in the workbook, use the sum of squared group totals and multiplier $G(n-1)/[(G-1)(n-2)]$ under the root with $t_{.975,G-1}$ for $G>1$ (CR1). Use differences $v_i^0-v_i$ to assess a paired change. These are descriptive large-sample fit uncertainties under district or group sampling of joint baseline and transformed outcomes. The districts are a census. The widths measure fit stability under these working sampling assumptions, excluding uncertainty in the transfer elasticities and GVA accounting. Few regions and cross-region dependence limit cluster inference. They are pointwise and exploratory.

## Results

All changes below are local-work minus observed, in exponent units. $H,C$ are the **initial** slope half-widths (HC1, CR1). $H_\Delta,C_\Delta$ are for the paired change. The last column gives the root mean square change of log residuals. Population bands are in thousands with lower endpoint included.

| System | n | observed | local | change | H | C | $H_\Delta$ | $C_\Delta$ | RMS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Great Britain | 378 | 1.15624 | 1.06957 | −.08666 | .13250 | .22099 | .09367 | .07573 | .15003 |
| England | 324 | 1.14405 | 1.05388 | −.09017 | .15374 | .25973 | .10887 | .08861 | .15516 |
| Wales | 22 | 1.22433 | 1.15044 | −.07390 | .21217 | — | .10555 | — | .07751 |
| Scotland | 32 | 1.16266 | 1.09795 | −.06471 | .18580 | — | .08448 | — | .13864 |
| London | 32 | −.15875 | .41205 | +.57080 | .86233 | — | .52402 | — | .42246 |
| GB outside London | 346 | 1.03872 | .99666 | −.04206 | .04910 | .08029 | .02104 | .01734 | .10242 |
| GB below 100 | 114 | 1.02650 | 1.07849 | +.05199 | .12825 | .18274 | .04160 | .04189 | .10367 |
| GB 100–200 | 168 | 1.25605 | 1.21918 | −.03687 | .27978 | .37795 | .10293 | .08334 | .10210 |
| GB 200+ | 96 | .34891 | .69457 | +.34565 | .83710 | 1.26055 | .61046 | .81794 | .26935 |
| Outside London 200+ | 70 | 1.01428 | .93733 | −.07695 | .19753 | .14777 | .07297 | .06092 | .10243 |

**Slope criterion.** No listed central shift exceeds the corresponding initial 95% half-width. This is also true for the remaining English regions and minimum-population cuts at 50,000 and 100,000 in the script. At that resolution isolation suffices for the exponent. This does not prove the effect is zero. Relative to **paired** uncertainty, the outside-London system, its 200+ subset and the below-100 band show detectable changes by both calculations. All Britain gives conflicting paired diagnostics. In London a large shift exceeds the paired HC1 width, but its exponent is poorly constrained. The London central employment core is a very influential, moderately populated unit.

**Local criterion.** [All 378 residual pairs](districts.csv) are provided. Below are examples under the common GB fit. GVA is in £ millions.

| District | Observed labor | Local labor | GVA | Local GVA | $e$ | $e^0$ | Change | Baseline log-mean H |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Westminster and City of London | 941802 | 116920 | 83017 | 21384.94 | 2.747 | 1.444 | −1.303 | .147 |
| Camden | 274230 | 109725 | 21242 | 11710.34 | 1.420 | .875 | −.544 | .143 |
| Lewisham | 79329 | 136225 | 4174 | 5932.23 | −.473 | −.051 | +.422 | .173 |

The absolute shift exceeds the initial log fitted mean's HC1 half-width in **195/378** districts. Using separately fitted samples, the counts are 239/346 outside London, 66/114 below 100,000, 84/168 in the middle band and 24/96 above or at 200,000. Thus dismissing commuting for the exponent alone misses substantial changes in the map of relative performance. The comparison is to uncertainty in the conditional mean, not to a prediction interval for a new district or a familywise significance test.

## Sensitivity and prior work

For Great Britain setting $\delta=0$ gives −.08314. Varying $\gamma$ to .50 and 1.04 gives −.07251 and −.11365. The upper stress case does not require interior equilibrium uniqueness because the observed endpoint is supplied and the other is forced. Omitting mobile workers gives −.08860. PPML directly on total GVA, tilting weight toward larger districts, gives −.06032. Log OLS, targeting geometric means, gives −.03009. Thus the national magnitude depends on weighting and the estimand. Outside London the corresponding central estimate of −.04206 changes to −.03952 without the externality, −.06047 for total-output PPML, and −.04006 for log OLS. In the high-elasticity stress case it reaches −.06653, exceeding the baseline HC1 width but remaining inside the clustered width. The central classification depends on independently specifying the economic response.

[Spatial-interaction models](https://arxiv.org/abs/2006.14140) and [US and Brazil commuting regressions](https://publications.pik-potsdam.de/pubman/item/item_26151_2/component/file_26352/26151oa.pdf?mode=download#page=3) already link flows with scaling. A [cross-national study](https://www.sciencedirect.com/science/article/abs/pii/S0264275126006062) also reports UK local-authority mobility and predictive gains in its abstract. [Monte and colleagues](https://pubs.aeaweb.org/doi/10.1257/aer.20151507) give a richer commuting and local employment equilibrium. The specific contribution here is a worker-conserving intervention on measured bilateral counts with externally constrained local elasticities, exact endpoint invariance to wage sorting, and explicit paired and baseline comparisons for exponents and deviations. The answer covers the domestic commuter channel. It assumes labor units are interchangeable and fixes residence, capital, industrial productivity, output prices, other flows and external access outside the modeled local interaction term. It does not extrapolate to migration, wage-induced participation changes, trade or long-run adjustment.

## Data and literature links

[GLA WU01UK catalogue](https://ckan.publishing.service.gov.uk/dataset/place-of-residence-by-place-of-work-local-authority1) · [GLA workbook](https://data.london.gov.uk/download/29jjq/04761f51-f805-4153-8570-b559a745c960/place-residence-place-work-local-authorities-uk-2011.xlsx) · [ONS catalogue](https://www.ons.gov.uk/economy/grossvalueaddedgva/datasets/regionalgvaibylocalauthorityintheuk) · [ONS 1997–2015 workbook](https://www.ons.gov.uk/file?uri=/economy/grossvalueaddedgva/datasets/regionalgvaibylocalauthorityintheuk/1997to2015/regionalgvaibylainuk.xls) · [UK 2011 share](https://fred.stlouisfed.org/data/LABSHPGBA156NRUG) · [Department for Transport review](https://assets.publishing.service.gov.uk/media/6706522a3b919067bb482e7e/dft-agglomeration-transport-appraisal-new-developments-research-directions.pdf) · [Altmann](https://arxiv.org/abs/2006.14140) · [Commuting network effect](https://publications.pik-potsdam.de/pubman/item/item_26151_2/component/file_26352/26151oa.pdf?mode=download#page=3) · [Intercity mobility networks](https://www.sciencedirect.com/science/article/abs/pii/S0264275126006062) · [Monte et al.](https://pubs.aeaweb.org/doi/10.1257/aer.20151507)

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007807/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14228#issuecomment-8210517134) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/20ab83d344796341961db44c921d22f465fabfec/problems/interdisciplinary/PC-007807-commuting-output) · [Sources and checks](README.md)
