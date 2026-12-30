# A pressure-jump predictor of hard-sphere glass stability

**Partial result.** The validated quantity is the empirical constant-pressure fit on the digitized data. The fixed-volume curve is an untested conjecture. It inserts the plateau scale $C=100$ and contains no density-change variable. Matched isochoric stability measurements are still required.

## Prediction and domain

Specify the glass former, preparation and readout. Use the additive polydisperse hard spheres of Fullerton and Berthier prepared by swap equilibration, then decompressed and evolved by ordinary Monte Carlo. Use their reduced pressure $p=P/(\rho k_BT)$, where $\rho$ is number density. Write $g=p_g$ for preparation and $f=p_f$ for the final fluid. Use the time to $1/e$ of the initial self-scattering correlation for $t_m$ and the analogous final equilibrium time for $\tau_\alpha$.

For their main additive series ($N=1000$) in Figure 5 I obtain the following empirical predictor for the constant-pressure route:
$$
 \boxed{\quad S_P=10^{(1-f/g)[A(g)+B(g)(f-20)]}\quad}
$$
$$
 A(g)=6.443478+0.174183(g-30),\qquad
 B(g)=0.645112+0.026001(g-30).
$$
Use the observed decompression range, approximately $23.7\le g\le38.5$ and $15.9\le f\le26.2$, **within the sampled combinations** in [the table](derived.tsv). There is limited support for high $f$ at large $g$. This is a calibrated prediction for one system, with no claim of a common law for thermal fictive temperatures or other interaction mixtures.

### Why this variable

During the fast initial expansion the glass structure is approximately retained. At the same final imposed pressure its intermediate volume per particle $v_*$ is below the final liquid value $v_f$. The dimensionless mechanical work of further expansion per particle is $P_f(v_f-v_*)/(k_BT)=f(1-v_*/v_f)$. In an inverse-reduced-pressure diagram the two branches meet at preparation. If their slopes differ, the fractional gap has a leading term proportional to $1/f-1/g$. The pressure-weighted gap thus suggests $X=1-f/g$. Because the transient density and hence its own reduced pressure differ from the final ones, this is a **proxy**, not an exact equation of state. Compressibility differences, cooperative volume and the conversion between microscopic transformation and the measured correlation can all change the coefficient.

Take $\log_{10} S_P$ proportional to this work proxy and expand the coefficient to first order in each pressure, including the mixed term. This enforces $S_P=1$ at zero jump and permits both an initial increase with preparation pressure and a turnover as the melting condition changes. For fixed $g$ with $B>0$ the unconstrained peak is at $(g+20-A/B)/2$ when this falls in the accessible range. Measurements outside that range would be needed to test extrapolated peaks. Extrapolation to arbitrarily low pressure is inappropriate.

## Reconstructing and testing the prediction

The source plots $t_m$ versus $f$ in Figure 5a and $S$ versus $\tau_\alpha$ in Figure 5b. Match connected colored curves by stroke color and then match vertices in order. Use the numeric color strip to recover $g$ and linear interpolation on the appropriate linear or logarithmic axis for each coordinate. The script ignores unattached comparison markers and the black nonadditive series. The lowest preparation has one unmatched endpoint in panel b, which is omitted. The table contains 93 paired estimates. The independent arithmetic check
$$
 |\log_{10} t_m-\log_{10}\tau_\alpha-\log_{10} S|<0.003
$$
holds across panels with maximum 0.00236. This checks digitization, not the independence of measurements derived from the same simulations. The apparent precision in the table is for reproducibility. The upper preparation label 38.52, for example, corresponds to about 38.5 in the text. Excluding two points with $f\ge g$ leaves 91 decompressions in eight preparations.

Use ordinary least squares for $\log_{10}S$ on columns $X$, $X(f-20)$, $X(g-30)$, $X(g-30)(f-20)$. In each test below refit after removing a whole value of the grouping variable and predict every removed point. Pool the errors over observations.

| Model | Leave one preparation out, RMSE | Leave one final pressure out, RMSE |
|---|---:|---:|
| $X$ only | .5640 | .5950 |
| first three columns | .1601 | .1533 |
| four columns | .1381 | .1258 |

In the four-column preparation test the median absolute log error is 0.0831 and the largest is 0.5045. For the largest additive stability at $g\simeq38.52,\ f\simeq20.65$ the digitized $\log_{10}S$ is 4.143, the full fit gives 3.938 and leaving that preparation out gives 3.835. Thus the most stable preparation is harder to extrapolate than the pooled error suggests. Perturbing all legend values independently by uniforms on $[-.05,.05]$, common within each curve, gives grouped RMSE from .1335 to .1431 over 200 draws. This tests digitization sensitivity only. The functional forms were explored on the published curves. These are grouped cross-validation results, not a blind independent experiment.

## Untested fixed-volume conjecture

At fixed volume the sample is first brought to the final volume. The isobaric expansion penalty during slow conversion is absent. A region that becomes liquid can instead exert excess pressure on its surroundings. Fullerton and Berthier report an order-$10^2$ fixed-volume stability scale even where the isobaric route reaches orders $10^4$–$10^5$ in their different systems. They do not tabulate a matched isochoric curve for every colored point.

For a quantitative crossover model let $s=t/\tau_\alpha$ and approximate the untransformed correlation by a compressed exponential. For the stable glass in Figure 4 the source reports melting exponents from about 2.8 to 4.2 for the scattering readout, with a much smaller equilibrium exponent. Use $\gamma=3$ for the crossover model and an integrated hazard $(s/S_P)^\gamma$. To represent access to an additional pressure-assisted route under the volume constraint, take an independent transformation clock contributing
$$
 (1-S_P^{-\gamma})(s/C)^\gamma.
$$
The available weight vanishes at zero jump and saturates for a very stable preparation. Adding hazards and imposing the same $1/e$ criterion gives
$$
 S_V=\left[S_P^{-\gamma}+(1-S_P^{-\gamma})C^{-\gamma}\right]^{-1/\gamma}.
$$
Calibrate **only the order of magnitude** $C=100$ to the reported fixed-volume scale. At $f=20.65$ the pressure fit and this conditional extension give

| $g$ | $S_P$ | $S_V$ |
|---:|---:|---:|
| 25.70 | 15.4 | 15.4 |
| 30.47 | 174 | 94.4 |
| 33.90 | 941 | 100 |
| 38.52 | 8690 | 100 |

At the nominal crossover $S_P=C$, the ratio $S_V/S_P=(2-C^{-\gamma})^{-1/\gamma}$ is about 0.79 for $\gamma=3$. As a sensitivity check, varying the exponent from 2.8 to 4.2 moves this factor from about 0.78 to 0.85. The model fixes the time at the $1/e$ level. Its single compressed shape should not be used for the equilibrium correlation near a zero jump.

By construction the conjecture gives near equality when $S_P\ll C$ and suppresses large stability gains when the slow path cannot expand. The constant-volume crossover shape is a falsifiable interpolation constrained by the published comparison, with no pointwise validation claimed. For a matched simulation one can test whether $(S_V^{-\gamma}-S_P^{-\gamma})/(1-S_P^{-\gamma})$ is constant, excluding zero jumps. Variation would call for a state-dependent assisted clock. The isobaric prediction and its grouped errors require none of this extra assumption.
