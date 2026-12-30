# Two perturbations identify migration and agglomeration feedback in rank-resolved cities

**Partial result.** The retentions 0.70 and 0.55 and the couplings g and h are assumptions. The four country exponent pairs locate the fixed points and influence the size of a composition shift. They do not change the predicted impulse responses. All four causal hypotheses remain open for the actual countries.

## What can be concluded

I use the **dynamical-model option** of the question. The specified systems are 128-city model economies anchored in four national cross-sections. The observational inputs are the displayed population and GDP exponent estimates for Brazil, Canada, Switzerland and Chile in H. V. Ribeiro et al., PDF p. 54. I use their central values as calibration targets, with no uncertainty or representativeness claim. The four near-adjacent country panels permit a reproducible small test.

| Anchor | $\alpha_0$ | $\beta_0$ | GDP slope if only the largest half are retained in the model |
|---|---:|---:|---:|
| Brazil | 0.92 | 1.00 | 1.049602 |
| Canada | 0.82 | 1.01 | 1.054211 |
| Switzerland | 1.21 | 1.13 | 1.195238 |
| Chile | 1.17 | 1.21 | 1.273081 |

Even the exact unperturbed city populations and outputs constructed below support **all four** causal mechanisms equally. The positive descriptive correlation of 0.883 for the four central pairs has no power to orient the arrows in this family. The model experiments below distinguish the mechanisms and reject a pure sample-change explanation when corrected cross-responses persist. All shocks, annual dynamics and city-level numbers below are predictions or simulations. No interventions are imputed to those countries.

## A city-level process

Write the slope vector as a fixed point plus a deviation. Subtracting that fixed point from the update leaves only the assumed two-by-two matrix with diagonal entries 0.70 and 0.55 and off-diagonal entries g and h. Thus every impulse response is a power of that matrix times the intervention. None of those entries was estimated from the four national cross-sections.

Hold boundaries, rank labels $i=1,\ldots,m$ and the GDP price basis fixed. Let $z_i$ be $-\log(i/m)$ centered across the $m=128$ cities. Write $x=1/\alpha>0$ and $b=\beta-1$. Set
$$
 N_i=P\,\frac{e^{xz_i}}{\sum_j e^{xz_j}},\qquad
 \log Y_i=(1+b)\log N_i+H_i,\qquad P=20\,000\,000 .
$$
A common output intercept is immaterial. The empirical survival probability at each distinct population is $i/m=(N_i/N_m)^{-1/x}$, an exact finite rank law. Take a persistent city productivity effect $H$ with zero mean and $z^\top H=0$. For the experiments residualize $z^2$ on $1,z$ and scale to population standard deviation 0.06. Full-sample log GDP regression with intercept has slope $1+b$. No individual city's growth elasticity is equated to that slope.

Let $\xi=x-x_0,\ \eta=b-b_0$ be within-system displacements. A fixed national environment sets $(x_0,b_0)$, potentially correlated across economies. Migration updates the resident count by an odds multiplier and a shared normalization,
$$
 N_i'=\frac{P N_i e^{z_i[-0.30\xi+g\eta]}}
 {\sum_j N_j e^{z_j[-0.30\xi+g\eta]}}.
$$
Congestion or restoring migration opposes departures of concentration from its baseline. The additional attractiveness of large cities responds to the per-resident productivity gradient with coefficient $g$. After relocation let next-period per-resident output be
$$
 \frac{Y_i'}{N_i'}=e^{H_i}(N_i')^{b_0+0.55\eta+h\xi}.
$$
This represents a persistent return to scale, with a possible effect $h$ of the prior size distribution, for example reduced network benefits with excessive concentration. Any such update is feasible with the fixed national total by transferring excess residents of shrinking cities to growing ones. Work on the positive-$x$ neighborhood preserving ranks. The two operations imply **exactly**
$$
 \binom{\xi'}{\eta'}=J\binom{\xi}{\eta},\qquad
 J=\begin{pmatrix}0.70&g\\ h&0.55\end{pmatrix}.
$$
Thus $g$ measures the returns-to-migration path, $h$ the redistribution-to-returns path. Derivatives in $\alpha$ coordinates have the opposite sign to those in $x$, with the nonsingular factor $-1/x^2$. At equilibrium the odds and per-resident productivity updates are identical for every $g,h$, proving the cross-sectional non-identification even with a fixed urban sample. One can let a common environment take four values determining the four baseline pairs. With $g=h=0$ this is a pure common-driver construction.

## Two specified interventions

Consider matched copies of each system at equilibrium with the same environment and shocks other than the interventions. Observe just after intervention and again one year later. Compare to an untreated copy.

* Transfer residents by multiplying current city populations by $e^{0.05 z_i}$ and renormalizing to $P$. Recompute contemporaneous GDP at the old productivity law. This is a relocation intervention holding the structural return fixed, so the initial displacement is $(0.05,0)$.
* At fixed residents, use an external productivity innovation multiplying per-resident output by $(N_i/N_*)^{0.02}$, with arbitrary common unit $N_*$. For this intervention the changed return is the initial productivity state. The initial displacement is $(0,0.02)$.

Neither treatment supplies further direct inputs after the initial measurement. The interventions are defined on quantities at each city, and these exclusions are testable in the model by recovering the two initial columns. A persistent subsidy, concurrent boundary reform or an independent direct effect on next year's destination attractiveness would need extra controls. Holding the initial GDP **level** fixed during relocation would generally change its scaling slope.

The predictions are as follows. The table applies at each anchor. A zero is an exact exclusion in the noiseless experiments.

| Model | $g$ | $h$ | Next $\Delta\beta$ after relocation | Next $\Delta x$ after innovation |
|---|---:|---:|---:|---:|
| Common environment only | 0 | 0 | 0 | 0 |
| Distribution affects returns | 0 | −0.09 | −0.00450 | 0 |
| Returns induce redistribution | 0.30 | 0 | 0 | 0.00600 |
| Feedback | 0.30 | −0.09 | −0.00450 | 0.00600 |

In particular, the last pair of measured responses in the feedback experiment excludes every one-way or common-only model in this class. The other three rows uniquely support the corresponding exclusions within the same class. Both diagonal retentions could instead be unknown. Let $D$ contain the measured two initial perturbation columns and $R$ their next-step counterparts. Then $J=RD^{-1}$ whenever $\det D\ne0$, including imperfectly targeted perturbations satisfying the next-step exclusion. If $D$ has rank one, a matrix $av^\top$ with $v^\top D=0$ can be added to $J$ without changing this one-step experiment. Stability remains for sufficiently small additions at an interior stable point. Multiple horizons can supply further independent columns. A held-out shock must follow $J^k$ at horizon $k$ in the linear regime. The code tests $(-0.04,0.015)$ for twelve annual steps across all sixteen cases. All spectral radii are at most 0.70.

If initial columns are exact, absolute errors below 0.00225 and 0.003 respectively on the two cross-responses suffice to distinguish the four tabulated alternatives by nearest response. For general $g,h$ a confidence interval containing zero does not establish its exact absence. With noisy inputs, $\widehat J-J=(\delta R-J\delta D)\widehat D^{-1}$ quantifies the sensitivity to weak or nearly parallel shocks.

## Composition check

For a retained subset $S$ with nonzero rank variance the GDP slope becomes
$$
 \widehat\beta_S=1+b+\frac{q_S}{x},\qquad
 q_S=\frac{\mathrm{Cov}_S(z,H)}{\mathrm{Var}_S(z)} .
$$
Use baseline residuals from the full fixed cohort to recover $H$, up to a constant. For changed samples use original rank coordinates and subtract $q_S/x$ each time. Estimate $x$ from the slope of log residents on the original $z$. Re-ranking a restricted sample or moving city boundaries would require its own observation map. Even a fixed subset with nonzero $q_S$ creates a spurious GDP response to redistribution through $1/x$.

The top-half intervention in the first table changes no city's residents or GDP. The corrected slope returns exactly to the full-cohort value for every anchor. This gives a falsifiable composition control and isolates the dynamic cross-responses in this family. Time-varying city-specific productivity correlated with the treatment, unmeasured national shocks affecting treated copies differently, or persistent direct treatment channels remove the identification guarantee. Choosing among mechanisms in the actual countries requires comparable perturbation data satisfying these exclusions.
