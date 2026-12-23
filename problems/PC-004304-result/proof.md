# A finite linear program for semiclassical localization modulo one BCC motion

Conditional on (H), for the finite-volume alternative in commensurate periodic Ewald cubes. Take translation eigenvectors in the ground space, or translation-average any ground density matrix. Use one rigid motion per measured configuration, independent of the requested window and tolerance.

For every fixed bounded rescaled window the two-sided defect probability is bounded uniformly in the box by an explicit rational finite-optimization function of density and tolerance. It vanishes at low density under (H), without assuming a quantitative classical rigidity estimate.

## Setting and energy convention

In the units of the question put $`h=\rho^{1/6}`$, $`s=2^{1/3}`$ and $`\Lambda=s(\mathbb Z^3\cup(\mathbb Z^3+(\tfrac12,\tfrac12,\tfrac12)))`$. Take a cube of side $`ms`$ with $`N=V=2m^3`$, $`m\ge1`$. Use periodic extensions to measure positions. The zero-mean Green function satisfies $`-\Delta G=4\pi(\delta_0-1/V)`$ on the torus. The energy includes half the regular part at the origin per particle. The quantum positional law, after spin summation, is stationary for the choices in the statement. The translation group acts unitarily on the ground space so pure states of this kind exist.

Here is the stationary Coulomb convention used in (H), with details to fix the long-wave prescription. Write $`C_R`$ for the count in a ball at the origin and $`v_R=4\pi R^3/3`$. Put

```math
A(P)=\int_0^1 {\bf E}_P[C_R(C_R-1)]\,{dR\over R^5}
 +\int_1^\infty {\bf E}_P[(C_R-v_R)^2]\,{dR\over R^5}.
```

At intensity one the electrostatic energy density $`e`$ with self-energy removed is

```math
2\pi e=A(P)-\int_0^1 v_R^2 R^{-5}dR-\int_1^\infty v_R R^{-5}dR.
```

In particular this computes exactly the classical Ewald energy per particle for the uniform translate of a periodic configuration.

For verification, the overlap of two radius $`R`$ balls separated by $`r\le2R`$ is $`v_R(1-3r/(4R)+r^3/(16R^3))`$. Its integral against $`R^{-5}dR`$ is $`\pi/r`$. Smooth each particle by a nonnegative smooth radial probability density $`\eta_\epsilon`$ supported in radius $`\epsilon`$. The smoothed neutral variance term integrated over all radii with factor $`1/(2\pi)`$ gives the field energy. Indeed at each nonzero frequency $`q`$ the integral of $`|\widehat{\mathbf1}_{B_R}(q)|^2`$ with that weight is $`2\pi/|q|^2`$ by Fourier transformation of the overlap identity (angular frequency convention). The transformation holds in distributions by integration against Schwartz tests, and pointwise off zero by homogeneity. The self subtraction inside the integral is $`\|\mathbf1_{B_R}*\eta_\epsilon\|_2^2`$. In the periodic case this is precisely Fourier summation of the neutral Green energy minus the isolated smeared particle energy, giving the stated regular part in the limit.

For general stationary laws with finite local second moments apply the same multiplier to the covariance spectral measure of the centered charge, normalized so variance of a test is the integral of its squared Fourier transform. This measure exists by the positive-definite distribution theorem (stationarity and local second moments give polynomial bounds). Tonelli applies before the self subtraction. The multiplier is also the minimum stationary field energy with Gauss law, since the longitudinal component is forced, with multiplier of magnitude $`4\pi/|q|`$ and field energy factor $`1/(8\pi)`$. An atom at zero gives infinite energy. On $`R\ge1`$ the smoothed variance integral converges by spectral domination or by Fatou if infinite. At $`R<1`$ the diagonal term cancels exactly. The remaining pair integral is against the positive reduced second factorial moment measure with kernel the truncated overlap integral convolved with the difference of two mollifiers' draws. This kernel tends to the unsmoothed one for $`r>0`$, vanishes beyond $`2+2\epsilon`$, and is at most $`\pi/r`$ by radial averaging. For finite $`A`$ this dominates integrably near zero since the omitted large-radius integral is bounded there. Otherwise Fatou suffices, including a coincident-pair atom. The remaining background term is $`-v_R^2`$. This proves the formula and explains why the stationary energy used here agrees with minimal-field renormalization.

A bounded $`A`$ controls the second moment of counts on each compact by integrating at larger radii. Vague tightness follows by count bounds on a compact exhaustion. For vaguely converging counting measures the counts converge for almost every radius. Thus by almost sure representation and Fatou, $`A`$ is lower semicontinuous. Finite $`A`$ for a stationary law forces intensity one by Jensen at large radii and simplicity by the small-radius term (a positive intensity of coincident pairs would contribute at least a constant times $`R^3`$). Consequently the stationary minimum exists by compactness and the finite BCC competitor. Hypothesis (H) identifies its value with $`A_*=A(P_\Lambda)`$ for the uniformly translated lattice.

## A uniform energy budget

For $`\sqrt h<0.4`$ take the normalized Slater determinant of translates of the first Dirichlet eigenfunction of a ball of radius $`\sqrt h`$, with common spin. Their supports are disjoint. The kinetic cost per electron is $`\pi^2 h/2`$. The difference of two independent orbital displacements is radial with second moment at most $`2h`$. Since $`\Delta G=4\pi/V`$ away from singularities, the spherical mean increases each distinct pair energy by at most $`4\pi h/(3V)`$, by subtracting the quadratic particular solution. The self term is unchanged. Hence the positional law $`P`$ of the actual ground state obeys by the variational principle and nonnegative kinetic energy

```math
A(P)\le A_*+2\pi(\pi^2/2+2\pi/3)h < A_*+51h .
```


Compute a rational $`U_k\in[A_*,A_*+1/k]`$ as follows. For $`R\le M`$ the factorial moment is the sum of the displayed overlaps over nonzero lattice vectors of length at most $`2M`$. For $`R\ge1`$ add $`v_R-v_R^2`$ to get the centered second moment. Integrate piecewise at half lengths using rational enclosures of the elementary constants and integrals. For $`R>M\ge1`$, Parseval gives the variance as the sum of squared ball transforms over reciprocal vectors $`q=(2\pi/s)z`$ with nonzero integral $`z`$ of even coordinate sum. Since the transform is $`4\pi(\sin x-x\cos x)/|q|^3`$, $`x=R|q|`$, the omitted tail is at most

```math
{32\pi^2\over M^2}(s/2\pi)^4\cdot52
```

by counting $`24l^2+2`$ vectors in each sup-norm shell and using $`\sum_{l\ge1} l^{-2}\le2`$. Increase integer $`M`$ until this is below $`1/(2k)`$ and use enclosure width below $`1/(2k)`$ on the integral.

## Explicit finite bound

Use $`k=\lfloor1/h\rfloor`$. Fix any integer $`j\ge1`$. Return 1 if $`k<10(j+3)`$. Otherwise enumerate all patterns in $`[-3k,3k)^3`$ of mesh $`1/k`$, with each half-open cell containing an integer from 0 to $`k^8`$, the last value denoting saturation. Put counts at lower corners. For each pattern average the following two scores over all mesh centers in $`[-k,k)^3`$, meaning grid vertices. Work relative to each center.

* For each interval $`[a,b]`$ of mesh $`1/k`$ partitioning $`[1/k,k]`$, let $`n_-`$ count snapped points of radius at most $`a-2/k`$, and $`n_+`$ count those of radius at most $`b+2/k`$. Set the upper count to infinity if its sum encounters saturation. Use the lower score $`(b-a)b^{-5} n_-(n_--1)`$ below 1. Above 1 use $`(b-a)b^{-5}`$ times the squared distance of $`[n_-,n_+]`$ to an outward rational enclosure of $`[v_a,v_b]`$ obtained by bracketing $`\pi`$ to width $`k^{-10}`$. Sum the scores to get cost. Each interval score bounds the true interval contribution from below, since snapping moves points by less than $`2/k`$.
* The bad score is one if there is saturation within sup radius $`j+3`$, or if no rotated translate of $`\Lambda`$ fits the snapped set with Euclidean tolerance $`1/(2j)`$ in both directions for sources in the closed cube of radius $`j+1`$ (sup norm). Otherwise it is zero. Partners may lie outside that cube. This is decidable by real closed field elimination. Use a rotation and a shift in the rotated conventional unit cell. Only sites with unrotated norm at most $`\sqrt3(j+2)+\sqrt3 s`$ need be listed.

Maximize mean bad score over probability distributions on the patterns with mean cost at most $`U_k+51/k`$. Call this rational LP value $`F(k,j)`$. The restriction and capping of the actual law is feasible by stationarity and the energy budget. Passing the snapped test implies passing the unsnapped two-way test on the cube of radius $`j`$ at tolerance $`1/j`$, including sites close to the boundary. Therefore $`F(k,j)`$ bounds the unsnapped failure probability at the origin.

## Why the computable bound vanishes

Fix $`j`$ and take optimizing laws along any sequence $`k\to\infty`$. Recenter each snapped pattern at a uniform grid center and extend by zero outside its translated domain. These random counting measures are vaguely tight. For any fixed ball of radius $`l\ge1`$, all interval scores inside $`[l+1,l+2]`$ together control its count squared up to constants depending only on $`l`$, using $`n_-`$ and the bounded target volumes. Any limit is stationary. Indeed translating by a fixed displacement rounded to the nearest grid vector changes the center law in total variation by $`O(1/k)`$, and translation acts jointly continuously in the vague topology.

Along a weakly convergent subsequence use a coupling giving almost sure vague convergence. Counts stay bounded on every fixed compact, so all local caps eventually become inactive. For almost every fixed radius, both interval counts tend to the limiting count and the two target endpoints tend to $`v_R`$. View scores divided by interval length as nonnegative step functions, zero on omitted radii. Fatou gives $`A(P_\infty)\le A_*`$. By (H) the limit is almost surely a single rotated translate. Vague convergence to this locally finite simple set ensures the two-way snapped test at fixed $`j`$ passes eventually, using that very motion. Indeed each limiting site has approximants and any unmatched sequence in the compact test cube would have a subsequential limit on the lattice. Thus the expected bad score tends to zero. This works on every subsequence.

## One registration

For the original configuration take the largest integer $`1\le i\le k`$ passing the unsnapped test at radius $`i`$ and tolerance $`1/i`$, and choose a witnessing motion, or the identity if none passes. A Borel choice exists. For example restrict the shift to the rotated closed conventional cell and use finite semialgebraic selection at fixed particle number, box and $`k`$ (only finitely many periodic images can enter). This single registration is independent of the requested window and tolerance. The tests are nested. For a window in $`[-D,D]^3`$ take

```math
j=\lceil\max(1,D,1/\delta)\rceil,\qquad f(\rho,\delta)=F(\lfloor\rho^{-1/6}\rfloor,j).
```

If the test for $`j`$ passes and $`k`$ is large enough, the chosen motion works there as well. The bound is uniform in $`m`$, so also controls thermodynamic limsups. It need not align remote grains over distances growing with the volume.

## Context and sources

The [B19 problem](https://open-quantum-problems.vercel.app/p/B19) and [the energy asymptotics](https://arxiv.org/abs/2610.20910) motivate the question. I use the classical ball decomposition of Fefferman and de la Llave. The contribution here is a certified finite-pattern bound and its convergence by stationary rigidity. I found no previous submission for this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4304) · [Source 1](https://open-quantum-problems.vercel.app/p/B19) · [arXiv 2610.20910](https://arxiv.org/abs/2610.20910)
