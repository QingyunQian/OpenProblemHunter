# An XXZ joint sign-null test with paired taper and dependence controls

Partial finite-sample result. The original significance claim tests a joint conditional null and does not identify a within-block independence scale.

## Revision and scope

### Taper sensitivity

Both xxz.py and xxonly.py produced the reported table using $\exp[-(12x/D)^2/2]$. The earlier prose incorrectly specified 6. [tapers.py](tapers.py) recomputes the spectra without eigenvectors and verifies every archived full-sample ramp bin. Only the Gaussian changes between columns. Each entry is ramp divided by (width A, width B, relaxation frequency), in that order.

|L,W|12 in exponent|6 in exponent|
|---|---|---|
|8, .70|9.508, 7.131, 3.697|same|
|10, .70|3.249, 3.249, .827|2.271, 2.271, .578|
|12, .40|5.100, 3.139, .597|3.566, 2.194, .417|
|12, .55|3.988, 2.493, .454|same|
|12, .70|4.985, 3.988, .709|same|
|12, .90|3.249, 2.436, .594|same|

The other nine points remain unresolved. Equality means the same selected ramp bin. At the two changing points the ramp frequencies fall from .16243 to .11355 and .18951 to .13249. See [full output](tapers.txt).

### Dependence sensitivity

In the main calculation condition on the complete energies and magnitudes. Require independent fair upper-triangle signs jointly within and between all retained blocks, and independent realizations. Disjoint blocks alone would not justify summing variances. For a weaker null retain within-block independence given the same conditioning but allow arbitrary dependence between blocks. For block numerator variances $v_b$ and the sample's total repeated-walk denominator $R$, the conditional variance of the normalized sample sum is at most $(\sum_b\sqrt{v_b})^2/R^2$ by Cauchy–Schwarz. Sum those upper bounds over independent realizations. The guaranteed absolute standardized ratios at .40, .55, .70 are then only 1.643, .522, .541. This bound cannot certify rejection for the weaker null. The [opposite-pair expansion](dependence.py) independently reproduces the old signed sums and variances before doing this check. See [output](dependence.txt). The later [#4389](https://github.com/OpenRSI-Foundation/physics-commons/issues/4389) concerns a different stream and disorder strength.

Qingyun Qian and Huai-Ming Yu

## Finite-size question and answer

In units with exchange and $\hbar$ equal to one take
$$H=\sum_{j=1}^{L-1}{\bf S}_j\cdot{\bf S}_{j+1}+\sum_j h_j S_j^z,\qquad h_j\sim{\rm Unif}[-W,W]$$
independently, open ends, total $S^z=0$. Random fields generically leave no spatial symmetry to resolve. Use the real basis. Our two probes are $A=\sum_{j=1}^L\cos(\pi(j-1/2)/L) S_j^z$ and $B=S_1^z$. The former picks the longest nonconstant reflecting spin harmonic. The latter overlaps it and faster harmonics. We do not fit an energy diffusion constant.

Measured frequencies are as follows. The last column includes $2\pi$ so a single exponential with rate $\gamma$ would give $2\pi\gamma$ there but $\gamma$ for a Lorentzian half width.

|L|W|ramp|width A|width B|spin relaxation|
|---|---|---|---|---|---|
|8|0.70|1.5444|0.1624|0.2166|0.4177|
|10|0.70|0.1624|0.0500|0.0500|0.1965|
|12|0.40|0.1895|0.0372|0.0604|0.3175|
|12|0.55|0.0955|0.0239|0.0383|0.2104|
|12|0.70|0.0988|0.0198|0.0248|0.1394|
|12|0.90|0.0512|0.0158|0.0210|0.0863|

All four diagnostics decrease with size at 0.7. At fixed size 12 both widths and the relaxation frequency decrease with disorder. The ramp broadly decreases, with no resolved ordering between 0.55 and 0.70. The two interlaced disorder halves give ramp estimates 0.137 and 0.095 at 0.55, 0.099 and 0.069 at 0.70. The width of A tracks the relaxation rate *without* the $2\pi$ to about a factor 1.4 at size 12. The ramp is several times that width in this convention. Do not transfer this ratio to ladders, other unfolding choices or larger systems. In particular the 70-dimensional sector at size 8 barely supports spectral statistics.

At each size for $W=1.4,2.4,3.4$ none of the four scale definitions below returns a resolved number. At size 12 the three mean adjacent gap ratios are 0.492, 0.423 and 0.396, while the normalized diagonal weights of A are 0.446, 0.796 and 0.923. A failed extraction has no frequency assigned. This does not locate a transition.

## Reproducible conventions

For sector dimension $D$ use ordered levels indexed from zero, central rows $[\lfloor D/4\rfloor,\lfloor 3D/4\rfloor)$, sample mean spacing $\delta$ there and disorder mean $d$ of that spacing. We use 256, 160, 100 draws per point respectively. There are 2,364 distinct calibration realizations. The additional 0.7 run at size 12 replaces the original using the same seed.

* Ramp. Use $x=(E-{\rm median}(E))/\delta$ on the whole sector, Gaussian amplitude $w=\exp[-(12x/D)^2/2]$. Compute the sample variance of $\sum w e^{-2\pi i u x}/\|w\|_2$ over disorder and divide by $2u-u\log(1+2u)$. Average in blocks of 15 on a 240-point log grid from .002 to .6. Take $d/u$ at the earliest block start above $2/D$ whose block and all later blocks stay within 30 percent of one, requiring at least three blocks. This uses local linear rescaling, no nonlinear unfolding. The smoothing and connected subtraction matter.
* Width. Average squared off-diagonal entries between central levels over pairs and disorder in unit bins of $|E_i-E_j|/\delta$. The first two bin heights must differ by at most half their mean. Take the left edge times $d$ of the first subsequent two consecutive bins below half this mean. This is a coarse shoulder proxy. At .40 for A the first heights are .0515, .0475, .0433 and .0395. We are testing a measured half-height band, without assuming exact flatness.
* Relaxation. Sum $|A_{ij}|^2\cos((E_i-E_j)t)$ over central rows and **all** columns including the diagonal, normalize per sample at zero and average. Use the first time below $1/e$ lasting six grid points with onset before $2\pi/d$. Use 120 log times from .2 to 700. Frequency binning at .001 gives absolute error at most $.0005t$ by Lipschitz continuity. The last two indices on each main line in the replay bracket the crossing allowing this error. At .40 both give index 67. Individual late-time oscillations need not be accurate.

For motivation, a sum of diffusive modes gives spectral terms proportional to $a_m\gamma_m/(\omega^2+\gamma_m^2)$, $\gamma_m=D_s(m\pi/L)^2$. For nonnegative weights the half width is at least the smallest rate in the sum, by evaluating every term there. Projecting out that mode changes the comparison. A small-amplitude slow tail can also leave the first time crossing almost unaffected. Coupled energy transport and deviations from diffusion are further reasons that our spin proxy need not equal the true slowest rate. The ramp contains no observable weights.

## Separate independence experiment

We tested the fully specified null of independent fair signs of the real upper-triangle entries conditional on energies and magnitudes, jointly across samples, across all retained blocks of a realization and within every retained block. A single eigenvector sign change is unphysical. Our statistic is invariant under all such changes.

On fresh samples split the central spectrum from its lower edge into consecutive **energy** intervals of width $b\delta$. Keep the final partial interval. Let $X$ be A in these blocks with zero diagonal and zero between blocks. For real symmetric zero-diagonal $Y$, write
$$R(Y)=2\sum_i(\sum_j Y_{ij}^2)^2-\sum_{ij}Y_{ij}^4,\qquad F(Y)={\rm tr}(Y^4)-R(Y).$$
The repeated-vertex walks have either the first and third vertices equal or the second and fourth equal. Inclusion-exclusion gives exactly $R$. Each remaining cycle enters eight times. Different unoriented simple cycles have an edge of odd multiplicity in their product, hence their sign products are orthogonal under the null. Thus for $Z=F(X)/R(X)$
$$\mathbb E_0 Z=0,\qquad {\rm Var}_0 Z=8 F(X\circ X)/R(X)^2.$$
No Gaussian or independent-level hypothesis enters. For 80 samples per field sum the $Z$'s and divide by the square root of the sum of their conditional variances to get $z$. Chebyshev gives two-sided probability at most $1/z^2$. A positive deterministic ETH normalization does not change the signs.

|W|A half width in spacings|b|mean Z|z|probability bound|
|---|---|---|---|---|---|
|.40|8|6|.02169|8.733|.01312|
|.55|5|4|.00575|2.322|.186|
|.70|4|3|.00359|1.776|.318|

Widths were set from calibration data before the new runs. Each lies strictly inside the corresponding pooled and both split half widths in **sample spacing units**. There are three held-out tests of A. Bonferroni gives a bound below .0394 for the strongest result. The other tests are inconclusive. Calibration also includes exploratory fixed-count blocks, which have uncontrolled energy spans and are excluded from this test. Only the null variance is used for the bound. It is not an uncertainty estimate for the physical mean.

The first result disfavors the joint conditional null in the collection of six-spacing blocks. It cannot locate the violation within an individual block. It does not rule out a narrower independent core, assign a sharp cutoff, or exclude independent variables with biased conditional signs. It tests many central windows together, not each center separately. This is consistent with Dymarsky's conditional distinction. For instance his Eq. (17) for a **local** probe of a 1D diffusive conserved mode gives $T_{\rm RMT}\gtrsim \tau L$, hence an independence scale at most of order $(2\pi/\tau)/L$. If a width stays comparable to $1/\tau$, that bound places independence parametrically inside the width. We do not impose its local-probe exponent on the extended A or extrapolate diffusion across the crossover.

## Regeneration

Use an empty working directory containing the scripts. The archived JSON files suffice for the quick check. To regenerate from Hamiltonians with NumPy 2.4 and SciPy 1.17 use

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir runs extra22
(cd runs && for l in 8 10 12; do python3 ../xxz.py "$l"; done)
(cd extra22 && python3 ../xxonly.py 12)
(cd runs && python3 ../gather.py && python3 ../hard.py 12)
cp runs/*.json .
python3 -B verify.py
~~~

The cuts files contain spacing, block width multiplier, statistic and conditional variance per sample. The averages contain pooled and split ramp ratios, times, correlation functions, binned matrix-element means and exploratory block statistics. Eigensolver roundoff can vary. The scripts specify all seeds.

## Sources

- [PC-4547](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4547)
- [Review and disorder crossover context](https://arxiv.org/abs/2403.07111)
- [Ceven et al., ladder comparison](https://arxiv.org/abs/2609.24602)
- [Dymarsky, in particular Eq. (17)](https://arxiv.org/abs/1804.08626)
