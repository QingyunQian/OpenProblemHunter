# Conditional scale separation and within-window exclusions at L=12 and W=0.6

Partial answer. Empirical within-window exclusions are confined to L=12 and W=0.6. The other comparisons do not determine an approximate independence window across sizes and disorder.

## Revision and scope

### Stability of the within-window exclusions

For the four tests on the 300-realization stream below, relax the conditional null for a single window to $\mathbb E T\le r$ and $\mathbb E T^2\le1+r$, where $T$ is the same standardized cycle statistic as in Section 4. Condition on the levels and the window magnitudes. All four tuning parameters $\theta$ are positive. Replace each factor by
$$
\frac{(1+\theta T)^2}{1+2\theta r+\theta^2(1+r)}.
$$
Each conditional expectation is at most one. The same averaging over windows, multiplication over independent samples, mixing over tuning parameters and four-test adjustment therefore work with arbitrary within-sample dependence. For a missing window use a factor at most one. This tests bounded moment violations, not total variation from a product law.

[robust.py](robust.py) evaluates [the grid](robust.txt) in table order below, with columns $r=0,.001,.005,.01,.02,.05,.1$. For the four-spacing energy test the adjusted bounds at .01 and .02 are 0.02019 and 0.19755. For the eight-spacing local spin test at .10 it is 0.02456. The grid is a sensitivity analysis of the same measurements. For each fixed $r$ the bound is valid, and the nested tests decrease in strength as $r$ grows. This does not locate a smaller passing width.

The pooled shoulder averages over energies and samples. It need not be the width of an energy-resolved ETH function. A two-wave decay time misses modes outside the chosen projection and need not equal the slowest coupled pole. No empirical equality between these proxies and those microscopic scales, or extrapolation of the above exclusions to other parameters, is made.

**Answer.** There is no common scale or fixed four-way ordering implied by the hypotheses of [the problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4547). In particular, even holding the spectrum, the conserved poles seen by a probe and the entire joint law of its normalized ETH entries fixed, one can vary the low-frequency width parametrically. For probes with no such tuning, the useful comparison involves two different weights on the slow rates. One counts return modes and the other weights them by their contribution to the zero-frequency height. Below we give exact criteria within the linear relaxation description, followed by a joint measurement through the loss of resolution and a test of independence that allows arbitrary dependence between energy windows. The latter rejects the independent symmetric ETH model even in windows well inside the measured half-height width.

**Prior work and scope.** The [review](https://arxiv.org/abs/2403.07111) discusses the crossover problem. [Ceven et al.](https://arxiv.org/abs/2609.24602), in particular Sec. V, find common diffusive scaling and close ramp and spectral scales in ladders. We use an open chain and state different conventions below. [Our earlier partial submission #4385](https://github.com/OpenRSI-Foundation/physics-commons/issues/4385) already studies spin, a ramp estimator and a conditional sign-cycle witness. We take that witness as prior work. Here the additions are the analytic scale comparison and obstruction, the full spin–energy relaxation matrix, size 14, and new within-window tests on independent disorder including energy. The earlier submission remains separate. We do not count the shared method as a second discovery.

## 1. A freedom that rules out a universal comparison

Use angular frequencies with $\hbar=1$. Write $s=2\pi/t_{\rm SFF}$, $b_A$ for the first **positive half-height** crossing of the off-diagonal variance normalized to one at zero, and $\gamma_A=1/\tau_A$ for the slowest coupled density rate. The height convention uses the squared ETH envelope. With $2\pi/\tau_A$ as transport frequency, divide every ratio to transport below by $2\pi$. Let $i_A$ denote the window of independence of the *normalized* random entries, with the symmetry-related transpose identified. An experimental definition requiring both flatness and independence takes the smaller of the two allowed widths.

Here is an exact transformation on any given finite-range Hamiltonian. Start with a Hermitian observable having a nonzero smooth low-frequency envelope. Define

$$
 B=f({\rm ad}_H/\Lambda)A,\qquad {\rm ad}_H X=[H,X],\qquad
 f(x)=0.1+0.9(1-x^2)^2 .
$$

For a local probe this increases the support radius by at most four interaction ranges, since disjoint terms commute. It preserves Hermiticity and the real symmetry class for a real probe in a real Hamiltonian. A positive scalar may be used to restore a norm convention. In the energy basis,

$$
 B_{mn}=f((E_m-E_n)/\Lambda)A_{mn}.
$$

Consequently:

* The SFF is identical. Every sign and, after division by the correspondingly transformed smooth envelope, every normalized entry is identical, sample by sample. Thus even high-order tests and the intrinsic $i_A$ agree. This algebra uses pointwise normalization, or bins narrow compared with $\Lambda$.
* Before scalar renormalization the projection on each exactly conserved quantity is unchanged by trace cyclicity. For relaxation defined by coupled hydrodynamic poles, the spectral cross density with any fixed density is multiplied by $f$, and the autocorrelation spectrum by $f^2$. In a pole description a purely decaying pole at $-i\gamma$ cannot be canceled since $f(-i\gamma/\Lambda)>0$. Equivalently, acting with the even differential polynomial on a long-time exponential multiplies its coefficient by the same nonzero factor. This concerns the **mode rate**. A first crossing of the filtered observable's own short-time autocorrelation can move considerably.
* Suppose the original normalized variance tends uniformly to one on $[0,\Lambda]$, with level spacing $\delta\ll\Lambda$. In units of $\Lambda$, the transformed curve there tends to $f(x)^2$. Its first half-height crossing converges to
  $$x_*=\sqrt{1-\sqrt{(1/\sqrt2-0.1)/0.9}}.$$
  Indeed this function is strictly decreasing on $(0,1)$ and crosses transversally. The convergence of the first crossing follows by bracketing on either side. Thus $b_B=(x_*+o(1))\Lambda$.

One can select distinct scales $\Lambda(L,W)$ between the spacing and the original plateau wherever that interval is parametrically wide. For example, when the smooth scale is $g$ and $\delta/g\to0$, take $\Lambda=g(\delta/g)^\alpha$ for any $0<\alpha<1$, assuming regularity on these shrinking intervals. This disproves a universal identification with either the ramp or transport even for probes of bounded spatial support. It also separates the measured plateau from normalized independence without postulating a particular distribution for the latter. One cannot infer a positive lower bound on independence from a plateau. The construction allows size- and disorder-dependent coefficients, and after unit normalization the low-frequency weight can become small. For a fixed microscopic observable, extra dynamical information is needed.

## 2. Quantitative comparison when relaxation controls the spectra

Here are conditions that can be checked or falsified without adopting a common fitted Thouless constant. The formulae are conditional. Locality alone supplies neither a Gaussian return theory nor Markovian decay.

**Ramp.** Suppose that after removal of the symmetry zero modes the ramp enhancement has the linear hydrodynamic form (cf. [Winer and Swingle](https://arxiv.org/abs/2012.01436), quadratic periodic-time theory)
$$
 K_c(t)/K_{\rm RMT}(t)=\prod_j(1-e^{-\gamma_j t})^{-d_j}.
$$
Write $g=\min\gamma_j$, $r_j=\gamma_j/g$, let $m$ count the slowest modes including degeneracies, and put $R(u)=\sum_j d_j e^{-r_j u}$. At relative tolerance $\epsilon$ the scaled onset $u_*=g t_{\rm SFF}$ solves
$$
 F(u_*)=\log(1+\epsilon)=a,\quad
 F(u)=-\sum_jd_j\log(1-e^{-r_j u}),\qquad
 R(u)\le F(u)\le {R(u)\over 1-e^{-u}} .
$$
These inequalities follow by integrating $1/(1-x)$ between 0 and $x$. Monotonicity makes the crossing unique in the model. If $R(u_0)\le C$ uniformly for some fixed $u_0>0$, then
$$
 -\log(1-e^{-a/m})\ \le\ u_*\ \le\
 u_0+\max\{0,\log[C/(a(1-e^{-u_0}))]\}.
$$
The lower bound keeps only the slowest factors, the upper uses $R(u)\le e^{-(u-u_0)}C$ for $u\ge u_0$. Conversely bounded $u_*$ implies bounded $R$ at a fixed argument by monotonicity. This is a necessary and sufficient criterion for $s=\Theta(g)$ in this description. For growing multiplicity the time can increase by at least order $\log m$ in units of $1/g$. If the log enhancement has uniform additive error $\eta<a$, the two crossings with targets $a+\eta$ and $a-\eta$ bracket a sustained onset, provided the model applies over the comparison interval. A crossing beyond the available ramp has no operational interpretation.

**Spectral width.** For a sum of decaying modes with nonnegative covariance weights $c_j$, Fourier transformation of $e^{-\gamma_j |t|}$ gives
$$
 P_A(\omega)={S_A(\omega)\over S_A(0)}
 =\sum_{j:c_j>0}{p_j\over1+(\omega/\gamma_j)^2},\qquad
 p_j={c_j/\gamma_j\over\sum_k c_k/\gamma_k}.
$$
Use the slowest such rate $\gamma_A$ when these are the coupled density modes. The width $v=b_A/\gamma_A$ is uniquely determined by
$$
 \sum_j p_j\,{v^2\over v^2+(\gamma_j/\gamma_A)^2}=\tfrac12 .
$$
In particular $v\ge1$. For a fractional drop $q$ replace $1/2$ by $q$, giving $v\ge\sqrt{q/(1-q)}$. If weight $p>q$ lies at rates at most $M\gamma_A$, keeping just that weight gives $v\le M\sqrt{q/(p-q)}$. Uniformly bounded $v$ is equivalent to the left hand side attaining at least $q$ at a fixed finite argument throughout the family. An error at most $\eta$ in $P_A$ brackets the first crossing by targets $q\pm\eta$ if both lie between zero and one and the model covers the bracket.

This explains a potentially large separation even with **nonzero** overlap with the slowest mode. Take two rates $\gamma_A,G$ with $G/\gamma_A\to\infty$ and fixed slow height fraction $p$. At half-height, for $p>1/2$ the width approaches $\gamma_A/\sqrt{2p-1}$ in relative terms. At $p=1/2$ it equals $\sqrt{\gamma_A G}$ exactly. For $0<p<1/2$ it approaches $G\sqrt{1-2p}$ in relative terms. These follow by substitution into the two-term equation. For a density cosine selecting a single diffusion pole one instead has $v=1$. If the probe is orthogonal to the slowest channel, $\gamma_A/g$ itself can grow.

Together these give
$$
 {s\over\gamma_A}={2\pi\over u_*}{g\over\gamma_A},\qquad
 {b_A\over s}={u_*v\over 2\pi}{\gamma_A\over g}.
$$
For open diffusive modes with fixed ratios of diffusion constants and bounded degeneracy, $\gamma_j=D_a(j\pi/L)^2$ gives a uniformly summable return trace, and a probe retaining more than half the height in a fixed set of low harmonics has the same $L^{-2}$ scaling. Disorder can change the diffusion constants, activate extra small rates, change the residues or curtail the ramp before it resolves. The statements apply equally to an anomalous common rate $g(L,W)$ when the criteria persist. They predict no universal drift with $W$ or universal prefactor. Even in the single-mode return formula $u_*=\log(1+1/\epsilon)$ depends on the ramp tolerance. The lower bound $v\ge1$ belongs to the positive exponential mixture and pole convention, and need not hold for empirical e-folding times or structured spectra.

**Normalized independence.** Under the relaxation and ETH assumptions of [Dymarsky, Eqs. (16)–(17)](https://arxiv.org/pdf/1804.08626), the slow nonequilibrium response and decaying connected autocorrelation enforce $T_{\rm RMT}\gtrsim\tau_A L^d$ in the regime of Eq. (16). In particular for the one-dimensional local diffusive case,
$$
 i_A=2\pi/T_{\rm RMT}\ \lesssim\ 2\pi\gamma_A/L,\quad
 i_A/b_A\ \lesssim\ 2\pi/(Lv),\quad
 i_A/s\ \lesssim\ u_*(\gamma_A/g)/L .
$$
The last two comparisons use the definitions of $u_*,v$. Thus common diffusive scaling of the first three scales still allows at most order $L^{-3}$ for independence in that example. There is no matching lower bound in this argument. The relaxation hypotheses must be rechecked for an engineered low-weight probe, a spatially extensive wave or a disorder crossover. We therefore test the finite-window implication directly.

## 3. Comparison using the same samples, including the crossover

Take an open spin-$1/2$ chain with exchange one,
$$
 H=\sum_{j=0}^{L-2}{\bf S}_j\cdot{\bf S}_{j+1}+\sum_{j=0}^{L-1}h_jS^z_j,
 \qquad h_j\ {\rm iid\ uniform\ on}\ [-W,W].
$$
Use total $S^z=0$. The real Hamiltonian has GOE as the chaotic reference. Generic fields break reflection and spin flip within a sample. For $L=10,12,14$ use respectively 800, 400 and 60 independent field samples at **each** $W=0.6,1,1.5,2,3$. Spectral spacings $\delta_r$ in realization $r$ come from the middle fifth of the ordered spectrum. Let $\delta$ be their sample mean.

Use $c_j=\cos(\pi(j+1/2)/L)$ and the following probes.

* $S=\sum c_j S^z_j$.
* $E=\sum c_j h_j S^z_j+\sum(c_j+c_{j+1}){\bf S}_j\cdot{\bf S}_{j+1}/2$. This assigns half of each bond energy to each incident site.
* $Z=S^z_{L/2}$, a local probe. Its longest spin-harmonic weight is small, since $c_{L/2}=-\sin(\pi/(2L))$. It can see many faster spatial harmonics.

We compute three distinct statistics.

1. **Ramp.** Set $\tau=t\delta_r/(2\pi)$, center the levels, and use $z=\sum f_n e^{-2\pi i\tau E_n/\delta_r}/\|f\|_2$ with a Gaussian filter of standard deviation 0.28 times the spectral standard deviation. Use the ensemble variance $\overline{|z|^2}-|\overline{z}|^2$ without a finite-sample correction (multiplicative expectation factor $(N-1)/N$ for iid samples). Divide by $2\tau-\tau\log(1+2\tau)$ and apply a nine-point uniform average on 145 logarithmically spaced points from 0.001 to 0.55. Take the first grid time from which the ratio stays within 18% of unity through 0.4, requiring onset by 0.2. Report $s=\delta/\tau_{\rm onset}$, with 12% and 25% sensitivity checks. This is a filtered central-spectrum convention. No global unfolding fit is applied.
2. **Plateaux.** In the middle half by rank use the mean squared off-diagonal entry per pair, pooled across samples in bins of $|\omega|/\delta_r$. Normalize by the first bin $[0,0.8]$ and interpolate the first half-height crossing at bin centers (0.4 then geometric centers with 29 edges from 0.8 to 512). Multiply by $\delta$. We suppress widths below three spacings or with the second bin differing from the first by over 20%. This resolution screen is a reporting convention. The raw diagnostics retain the crossings, including failures.
3. **Transport.** In that middle subspace project each wave off $1,H$ by least squares on the diagonal. Form the ensemble-averaged real symmetrized correlation matrix $C_{ab}(t)=\overline{\sum_{mn}A^a_{mn}A^b_{nm}\cos((E_m-E_n)t)/D_{\rm mid}}$, $a,b=S,E$. Keep residual diagonal memory $C_\infty$. In an individual disordered sample spin and energy can mix. The cross term averages to zero in the symmetric field distribution by simultaneously reversing spins and fields. We retain the measured off-diagonal term. Define the slowest wave estimate $\widehat g$ by the inverse first time at which
$$
 \max_{v\ne0}\ {v^T C(t)v\over v^T C(0)v}\le e^{-1}.
$$
This optimizes over all linear combinations of the two longest density waves at each time. For a complete two-mode semigroup with symmetric relaxation in susceptibility-normalized variables this quotient maximized over directions is precisely the slower exponential, by diagonalization. For the actual chain it is a finite-time estimator in that subspace. The separately reported $\widehat\gamma_S,\widehat\gamma_E$ use their respective diagonal quotients and interpolation. A probe confined to one decoupled channel uses its own rate. If it couples to both slow rates the asymptotic pole comparison uses the slower one, even when its residue is tiny. No inference that two waves exhaust every slow operator is required. Discard a crossing if the corresponding frozen quotient is at least $1/e$ or the time grid runs out.

Time points are $k\pi/16$ for $0\le k\le1024$. [sample.py](sample.py) rounds each transition frequency to the nearest 0.0005 and uses a type-I cosine transform. The worst error in any normalized quotient is $0.00025t$, because each directional spectral weight is nonnegative, the weights sum to the zero-time value and cosine is 1-Lipschitz. The same holds for the maximum. [modes.py](modes.py) brackets the first **grid** crossing using these two envelopes. At $L=14,W=0.6$ this gives $[0.02037,0.02214]$ in rate units, before sampling error. At $W=1$ it gives $[0.00724,0.00936]$. This bound does not control continuous interpolation or projection onto a two-dimensional subspace.

### Measured frequencies

A dash denotes failed resolution. Only rows with at least one resolved relaxation or ramp are shown here. The [full output](check_output.txt) includes all failures.

| $L$ | $W$ | $s$ | $b_S$ | $b_E$ | $b_Z$ | $\widehat g$ | $\widehat\gamma_S$ | $\widehat\gamma_E$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|10|0.6|0.11258|–|0.21789|0.53802|0.04209|0.04239|0.14111|
|12|0.6|0.07147|0.02163|0.06266|0.19297|0.02927|0.02932|0.10416|
|14|0.6|0.05417|0.01582|0.04694|0.11541|0.02131|0.02135|0.07982|
|10|1|–|–|–|0.07008|0.01102|0.01103|0.03234|
|12|1|0.03019|–|–|0.02472|0.01037|0.01038|0.02286|
|14|1|0.01472|0.00542|0.00846|0.01281|0.00838|0.00839|0.01770|

At $W=0.6$, $L^2\widehat g$ stays close to 4.2. The ramp to slow-wave ratios are 2.675, 2.442, 2.542. At sizes 12 and 14 the spin width is about 0.74 times the slow-wave rate, while the energy width is 2.14 and 2.20 times that rate. The local width is considerably larger. In units of the **energy** relaxation rate the energy widths are only 0.60 and 0.59. These differences are detectable even though the ramp and the energy shoulder are close. In particular the positive exponential pole model alone cannot be read literally with these finite-time estimators.

At size 14, increasing $W$ from 0.6 to 1 lowers the ramp to slow-wave ratio from 2.54 to 1.76 and the energy width to slow-wave ratio from 2.20 to 1.01. The spin width goes from 11.9 spacings to just 3.7. The gap ratio is still near 0.53 in both cases. For $W\ge1.5$ all three sizes fail the ramp test, the widths are below three spacings and the frozen fractions invalidate the slow-wave comparison. At size 14 the maximum frozen quotient goes from 0.414 at 1.5 to 0.704 at 2 and 0.919 at 3, with the adjacent gap ratio falling from 0.499 to 0.402. Taking ratios of the formal crossings here would create an artificial scale comparison.

For uncertainty, resample 20 disjoint equal-sized groups of realizations with replacement 250 times, preserving pairing of observables. For example at size 14 and $W=0.6$, the 10th–90th percentiles of $s/\widehat g$, $b_E/\widehat g$ and $b_E/s$ are respectively $[1.81,2.75]$, $[2.10,2.34]$ and $[0.78,1.27]$. At $W=1$ they are $[1.62,2.15]$, $[0.90,1.12]$, $[0.45,0.64]$ among 248 valid draws. Changing the ramp tolerance to 12% or 25% gives $s=0.04546$ or $0.05913$ in the former case and $0.01291$ or $0.01833$ in the latter. These are descriptive sensitivities. Finite-size data do not establish a dynamic exponent or a transition disorder.

## 4. Does a resolved plateau imply independence?

Here the testable null is the real independent symmetric ETH model within a specified energy window. Given the levels and **that window's** magnitudes, its unordered off-diagonal signs are independent fair signs. Dividing by any positive entrywise ETH envelope leaves this implication unchanged. This is a necessary condition for independent real symmetric centered Gaussian entries. It is stronger than zero covariance or independence of a few fixed indices, and the test is sensitive to accumulated small correlations.

For a zero-diagonal real symmetric block $Y$, write $Y^{\circ2}$ for entrywise squaring. Set
$$
 X(Y)= {\rm tr}\,Y^4-2\sum_i(\sum_j Y_{ij}^2)^2+\sum_{ij}Y_{ij}^4 .
$$
The subtractions remove backtracking walks by inclusion-exclusion. Each undirected simple four-cycle occurs eight times. Under independent signs its product has expectation zero, and different undirected cycles are orthogonal since some edge occurs just once. Thus
$$
 {\mathbb E}_0 X=0,\qquad {\mathbb E}_0 X^2=8X(Y^{\circ2}).
$$
This statistic survives eigenvector sign changes. [window.py](window.py) also enumerates all 64 sign patterns on four levels. An initial independent 100-sample energy check at size 12, $W=0.6$, width $8\delta_r$ gives a signed excess 0.054697 relative to the backtracking term and 22.14 conditional standard deviations assuming joint independence **across** windows. We use it only as a pilot for the following stronger check.

### Removing the assumption between windows

Use **300 fresh realizations**, seeds 935000 through 935299, at $L=12,W=0.6$. Partition the middle half by energy into disjoint windows of width $w\delta_r$ starting at its lowest energy, including any last truncated window. Retain windows with at least four levels. Set $T=X/\sqrt{8X(Y^{\circ2})}$ when the denominator is positive. Within each sample average the factors
$$
 F_\theta(T)={(1+\theta T)^2\over 1+\theta^2}
$$
over its retained windows. Use factor one for a degenerate or empty test. Each factor is nonnegative with null expectation one by the two moments above. Conditional on the levels, the window count and partition are fixed. Linearity gives expectation one for their mean **regardless of dependence across windows**, even if the magnitudes in one window carry information about another. Multiply these means over independent disorder samples, then take the arithmetic mean of the products for $\theta\in\{0.05,0.1,0.2,0.4\}$. The resulting statistic $e$ has null expectation one. Markov's inequality and a union bound for the four prespecified comparisons on this fresh stream give adjusted bounds $\min(1,4/e)$. No normal tail approximation is used.

| probe | measured half-width in spacings from the main stream | $w$ | windows | $e$ | adjusted bound, rounded up |
|---|---:|---:|---:|---:|---:|
| energy wave |13.6|8|18,223|$9.73\cdot10^{25}$|$4.12\cdot10^{-26}$|
| energy wave |13.6|4|22,950|2240.18|0.00179|
| spin wave |4.7|4|22,950|450.32|0.00889|
| local spin |42.0|8|18,223|$3.54\cdot10^{12}$|$1.14\cdot10^{-12}$|

For the energy wave the first two normalized bins are 1 and 0.9988, and at 3.59 spacings the value is still 0.825. Its main-stream 10th percentile half-width is 0.05978 in physical units, compared with mean spacing 0.004592. The test is inside an **ensemble** half-height shoulder. It does not assume every realization has the same width or a perfectly flat top. The local test gives a particularly large separation. [audit.py](audit.py) changes the eigensolver driver, reconstructs energy matrix elements from the basis transitions and evaluates distinct vertices by opposite pairs instead of the trace subtraction. All 82,346 window instances match, with maximum absolute change below $8\cdot10^{-7}$ in $T$. See [audit output](audit.txt).

Therefore even in a regime with a visible ramp and a broad local shoulder, independent symmetric entries already fail inside much narrower windows. This gives an upper exclusion for a nested independence criterion, without determining the first smaller width that would pass. A finite rejection cannot prove the asymptotic Dymarsky exponent. Conversely that asymptotic bound alone would not give these finite-window exclusions. The conditional comparison leaves the general empirical independence window and physical scale matching open.
