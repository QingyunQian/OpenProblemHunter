# Canonical free-energy recovery and local entropy balance for unscreened quantum jellium

The thermodynamic equilibrium construction at positive temperature. I use a stationary free-energy variational criterion and the local energy–entropy inequality on neutral observables. Translation symmetry breaking is left open.

At fixed positive temperature and density, periodic canonical free energies per volume converge to the minimum stationary Coulomb free-energy functional. Local trace-norm accumulation states attain it and satisfy the unscreened neutral energy–entropy inequality. An oversupply and fermionic partial trace repair the particle number for every target cube.

The existence of the scalar jellium free-energy limit and agreement in the neutral canonical ensemble are classical results of [Lieb and Narnhofer, J. Stat. Phys. 12, 291 (1975)](https://collaborate.princeton.edu/en/publications/the-thermodynamic-limit-for-jellium/). I address identification with a minimum over stationary states, attainment by local limits of canonical Gibbs states, and the unscreened local energy–entropy inequality in the periodic convention.

## Statement and energetic facts

Use a periodic cube of volume $`V=N/\rho`$ with $`N`$ spin-half fermions, kinetic operator $`-\Delta/2`$ and the zero-mean periodic Ewald kernel including the regular self constant. Fix $`T>0`$, with entropy in natural units. Write $`f_N`$ for the canonical Gibbs free energy per volume. I prove

```math
\lim_{N\to\infty}f_N=\min_\omega\{e(\omega)-T s(\omega)\}
```

over stationary gauge-invariant locally normal states of density $`\rho`$ and finite specific kinetic and neutral Coulomb energy as in the linked proof. Every local limit of the canonical Gibbs states minimizes this functional and satisfies the local inequality below.

For precision the following are the parts of [the companion argument](../PC-004302-result/proof.md) used here. They are estimates on states, independent of ground-state minimality.

1. Sections 2–3 split the energy into kinetic, nonnegative short pair and nonnegative smooth field terms minus $`w_0 M^2/(2V)+Y(0)M/2`$ in a sector with $`M`$ particles. Here $`w_0`$ is the integral of the short kernel, $`Y`$ the isolated smooth Coulomb part. With bounded positive terms per volume, stationary fixed-density canonical states are locally trace compact, with no loss of density. All three positive terms are lower semicontinuous. In the limiting smooth field term the covariance multiplier is $`4\pi|\widehat\eta(k)|^2/|k|^2`$ integrated against the charge spectrum, with infinite weight at zero.
2. Section 4 makes a normal gauge-invariant trial state on a torus of volume $`V=M_0/\rho`$ from any competitor. It embeds one-particle functions by the two masks $`(\chi_L f,\zeta_L f)`$ into the competitor and a free seam gas. It has $`\mathbb E M=M_0`$, $`\operatorname{Var}(M)=o(V^2)`$, and mean energy density at most $`e(\omega)+O(\delta)+o(1)`$ for seam fraction parameter $`\delta`$. On the central cube occupying fraction $`1-O(\delta)`$ its restriction agrees exactly with the competitor. On the complement the expected kinetic energy is $`O(\delta V)+o(V)`$ for fixed $`\delta`$ by the product rule.
3. Sections 5–6 pass neutral energy forms whenever the three positive energies converge separately. This uses short-pair uniform integrability and annular Fourier cutoffs on the smooth field, exploiting $`\|[n_k,A]\|=O_A(|k|)`$ as $`k\to0`$ for a neutral smooth local polynomial. The result is computed from the limiting state and is independent of the annular exhaustion.

## Definitions and precise transfer lemmas

The energy $e(\omega)$ is the sum of the specific kinetic and two positive pair and field terms, with the background and self constants, in Appendix A2. For a cube $Q_l$ let $\Gamma_l$ be the density matrix of its Fock restriction. The entropy density is $s(\omega)=\lim_{l\to\infty}[-\operatorname{Tr}\Gamma_l\log\Gamma_l]/l^3$. Subadditivity and the ideal bounds below give this limit. For neutral polynomials in smooth compactly supported CAR fields define

$$\mathcal D(B,A)=\omega(B^*[K,A])+\omega(B^*[W_D,A])+
 \lim_{f\uparrow1}\omega(B^*[U_{fy},A]).$$

Here the first commutator acts by the one-particle kinetic operator on the test spinors. The second uses the distinct short pairs in a region containing the interaction neighborhood. The last uses the quadratic centered density with kernel of transform $fy$ and coefficient one half, first forming the commutator, then taking expectation. Annular cutoffs, the convergence assumptions and independence of exhaustion are detailed in A6. Put $B=A$ for the diagonal form.

* **Decomposition.** In each fixed-number periodic cube with the self convention above, the identity of A2 is exact for sufficiently large sides. For stationary, gauge-invariant locally normal states with finite positive terms it defines a smearing-independent density.
* **Compactness.** For stationary canonical states with fixed density and uniformly bounded positive energies per volume, restrictions are locally trace-norm precompact. Any diagonal limit preserves density and stationarity, and each positive term is bounded above by its corresponding lower limit. The proof in A3 uses the Slater example only to provide an energy bound at zero temperature. Here the entropy comparison supplies that bound instead.
* **Recovery.** For any such stationary competitor, the mask construction of A4 supplies the sector mixture, number concentration and central agreement used below. Only the trial-state construction is used in the entropy argument.
* **Convergence of neutral forms.** If in addition all three positive terms converge to their limiting values separately, then the displayed form exists and is the limit of the finite commutators. In A6 invoke this equality in place of the zero-temperature minimum argument of A5. The last ground-vector positivity step of A6 is specific to ground states. At positive temperature use the finite Gibbs inequality in the main proof instead.

The appendix includes the arguments from the [companion at this same revision](../PC-004302-result/proof.md). The symbols $e_*$ and ground vectors in that appendix refer only to the zero-temperature specialization, with $e_*$ the lower limit of the canonical ground energy densities. No evaluation of that limit or acceptance of the other submission is assumed.

## Entropy and compactness

Write $`S`$ for von Neumann entropy. For a region with total kinetic energy expectation $`K`$ and expected number $`M`$, the ideal Fermi comparison gives for $`\alpha>0,b\ge0`$

```math
S\le\alpha K+b M+e^{-b}\operatorname{Tr}_{1}\exp(\alpha\Delta/2).
```

This follows from nonnegativity of relative entropy and $`\log(1+u)\le u`$. Use periodic boundary on a torus and Neumann on restrictions. The one-particle trace, including spin, is bounded by $`C_\alpha\prod_j(1+l_j)`$ on a rectangular box of sides $`l_j`$ by summing one-dimensional Gaussian series. For disjoint rectangular pieces sum the bounds by subadditivity. All restrictions are of even states, so Fock factorization gives the usual entropy inequalities, with no ambiguity from fermionic ordering.

Canonical Gibbs free energies have uniform upper bounds by plane-wave Slaters. Taking $`\alpha<1/(2T)`$ and $`b=0`$ gives uniform bounds on all three positive energies per volume. Hence local trace compactness applies. On a fixed cube entropy is upper semicontinuous along these states. Indeed compare to the normalized free Fock Gibbs state with generator $`\alpha(K_{\rm op}+\mathcal N)`$ in relative entropy, use lower semicontinuity of relative entropy and the common local energy bound, and finally send $`\alpha\downarrow0`$ in the resulting error.

For a stationary competitor define $`s`$ as the limit of cube entropy divided by volume. This equals the infimum over cube sides by subadditivity, tiling with a fixed cube and estimating the remaining finitely many strips by the preceding bound. Their combined entropy divided by the large volume vanishes even when the leftover width tends to zero. The kinetic energy on restrictions is the gradient integral and the density is constant. The same tiling on a convergent sequence of canonical tori, using translation invariance and local upper semicontinuity for fixed tiles, gives

```math
\limsup S_N/V\le s(\omega).
```

The lower bound on limiting free energy follows along every such subsequence.

## Recovery and sector weights

For the masked trial, Araki–Lieb bounds the total entropy below by central entropy minus seam entropy. The former is at least the central volume times $`s(\omega)`$. Splitting the seam into rectangular strips and using the ideal estimate and the seam kinetic bound shows its entropy is $`O(\delta V)+o(V)`$. Thus the mean trial energy minus $`T`$ times the trial entropy, per volume, is at most $`e(\omega)-Ts(\omega)+O(\delta)+o(1)`$.

Write $`p_M`$ and $`\Gamma_M`$ for number weights and sector states. The mixing entropy is at most $`1+\log(1+M_0)`$ by comparison to a geometric law, so removing it costs $`o(V)`$. For arbitrarily large target $`N`$ take

```math
M_0=\lceil(1+\epsilon)N\rceil,\qquad 0<\epsilon<1/4.
```

Retain sectors $`|M-M_0|\le\epsilon N/2`$. At fixed $`\epsilon,\delta`$ the discarded probability and the discarded weighted second moment of $`M/V`$ tend to zero. Their free energy contribution is bounded below by $`-o(V)`$, using the positive decomposition and the ideal comparison with $`\alpha<1/(2T)`$. The retained normalized weights therefore give an average sector free energy per original volume at most the trial upper bound plus $`o(1)`$. In these weights the mean kinetic energy, mean absolute value of potential expectation, and mean entropy are all $`O(V)`$, with limsup constants uniform for small $`\epsilon,\delta`$. This follows from the bound on the trial energy and second moment of number and the same entropy comparison.

## Exact number repair

Every retained sector has $`M\ge N`$. In first quantization trace out $`r=M-N`$ particles, leaving an antisymmetric $`N`$-body state. The kinetic expectation is multiplied by $`N/M`$, and the Ewald pair expectation by $`N(N-1)/(M(M-1))`$ by permutation symmetry. The regular part is linear in $`M`$ and bounded in absolute value by $`CM/L`$ by periodic scaling. Thus the mean energy change divided by $`V`$ is $`O(\epsilon)+o(1)`$.

The entropy loss is at most the entropy of the discarded marginal by subadditivity in the labeled tensor split. That marginal is supported on the antisymmetric $`r`$-particle space, and its kinetic expectation is $`r/M`$ times the old one. By the ideal comparison with $`\alpha=1`$, $`b=\log(1/\epsilon)`$ its average entropy divided by $`V`$ is at most $`C\epsilon(1+|\log\epsilon|)+o(1)`$. This estimate avoids an entropy cost of order $`r\log V`$ from treating the discarded particles as distinguishable.

Dilate the resulting $`N`$-particle states to volume $`N/\rho`$. Kinetic and potential energies scale by the inverse squared and inverse first length ratios respectively, and entropy is unchanged. The volume ratio is $`1+O(\epsilon)+o(1)`$, so after averaging, the canonical variational principle gives

```math
\limsup f_N\le e(\omega)-Ts(\omega)+C\delta+C'\epsilon(1+|\log\epsilon|).
```

First the volumes grow, then $`\epsilon,\delta`$ can be sent to zero. This proves the assertion for the entire sequence. Equality for any accumulating Gibbs state forces convergence of each positive energy and of entropy per volume along its subsequence by the separate semicontinuities.

## Unscreened local equilibrium condition

For every smooth compactly smeared neutral CAR polynomial $`A`$ the limiting state obeys

```math
{\cal D}(A,A)\ \ge\ T\,\omega(A^*A)\log{\omega(A^*A)\over\omega(AA^*)}.
```

Here the left side is the unscreened local form in Section 6 of the companion proof. The right side is the lower semicontinuous extended relative-entropy expression, with zero when its first argument vanishes. To prove the inequality use an energy eigenbasis on the fixed-number torus. For Gibbs probabilities $`p_i`$, the finite left side divided by $`T`$ is

```math
\sum_{i,j}p_i|A_{ji}|^2\log(p_i/p_j).
```

The log-sum inequality gives the required finite-volume bound. This also follows for countably many indices by relative entropy, since the negative part is summable by boundedness of $`A`$ and the energy tests have finite forms. Local trace convergence passes the right side by lower semicontinuity, and separate energy convergence passes the left by the imported form estimate. In particular every neutral local unitary in this algebra has nonnegative energy cost. Neither the variational principle nor this local inequality alone selects a symmetry-broken equilibrium.

## Context and sources

This builds on my zero-temperature [#5673](https://github.com/OpenRSI-Foundation/physics-commons/issues/5673), specifically its [energy and local form lemmas](../PC-004302-result/proof.md). Here I add entropy control, recovery at every canonical number, and passage of the finite Gibbs inequality. [Seiringer](https://arxiv.org/abs/math-ph/0601051) concerns thermodynamic estimates in a different regime. No new priority is claimed for scalar thermodynamic limits in isolation.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4305) · [arXiv math-ph/0601051](https://arxiv.org/abs/math-ph/0601051) · [Source 2](https://open-quantum-problems.vercel.app/p/B19)

## Appendix A. Energetic arguments in full

### A2. A positive decomposition

Choose a real nonnegative radial smooth probability density $`\eta`$ of compact support positive near zero. Write

```math
Y=\eta*\eta*|\cdot|^{-1},\quad w=|\cdot|^{-1}-Y,\quad
 y(k)=4\pi|\widehat\eta(k)|^2/|k|^2,\quad w_0=\int w .
```

Use angular frequencies. By Newton's theorem $`w`$ is nonnegative and compactly supported, with the Coulomb singularity. With $`n_k=\sum_j e^{-ikx_j}`$, the exact potential in any sector of size $`M`$ for large $`L`$ is

```math
U_L={1\over2}\sum_{i\ne j}w_{\rm per}(x_i-x_j)
 -{w_0 M^2\over2V}
 +{1\over2V}\sum_{k\in(2\pi/L)\mathbb Z^3\setminus\{0\}}y(k)n_k^* n_k
 -{M\over2}Y(0).
```

Indeed periodize the short part and subtract its mean. The smooth part has the indicated nonzero Fourier coefficients and regularization subtracts the isolated smooth self term.

In a stationary infinite state let $`P`$ be the specific ordered pair measure, defined by integrating the expected distinct-pair sum first in the first coordinate against Lebesgue measure and then in the displacement against $`P`$. Let $`S`$ be the positive covariance spectral measure of $`n-\rho`$, in the convention

```math
\operatorname{Var}(n(f))=\int|\widehat f(k)|^2 S(dk).
```

Here $`n(f)`$ is the particle density tested against $`f`$. This follows from the positive-definite distribution theorem for the stationary commuting position measurements, with finite local second moments ensuring temperedness. Its real-space covariance is $`\rho\delta_0+P-\rho^2 dx`$. Define

```math
e=K+\tfrac12\int w\,dP-\tfrac12 w_0\rho^2+
 \tfrac12\int y\,dS-\tfrac12\rho Y(0),
```

where $`K`$ is the specific kinetic energy from the one-body gradient form. Use $`y(0)=+\infty`$. Minimize over stationary locally normal gauge-invariant states with finite displayed positive terms. Changing smearing leaves this expression fixed by Fourier pairing of the difference of the two smooth kernels (their singular parts at frequency zero cancel). Finite energy excludes a zero-mode atom. This convention is the neutral Coulomb form, including the entire low-frequency field.

### A3. Compactness and lower bound

Plane-wave Slater states filling bounded momenta give a uniform upper bound. Their ordered pair density is at most $`\rho^2`$ and $`\langle n_k^* n_k\rangle\le N`$ for $`k\ne0`$, by the projection formula. The reciprocal Riemann sum of $`y`$ divided by $`V`$ is bounded, including at zero by lattice shells. Thus the three positive terms per volume in Section 2 are bounded separately.

Translation invariance gives bounded expected Neumann kinetic energy and number on each fixed cube. Their sum has compact resolvent on local fermionic Fock space, by the one-particle spectral decomposition. Spectral truncation therefore gives trace-norm compactness of the local density matrices (the trace-norm tail including cross terms is bounded by twice the square root of the discarded probability plus that probability). For a diagonal exhaustion take a consistent limit. The short pair term controls the second moment of the local number by covering a cube by finitely many subcubes on whose differences $`w\ge1`$. Thus the density passes to the limit. The kinetic and short terms are lower semicontinuous by positive truncation, averaging the first position against a fixed smooth probability test for the latter.

Use $`S_L=V^{-2}\sum_{k\ne0}\langle n_k^*n_k\rangle_L\delta_k`$ in these fixed-number stationary states. For each compactly supported smooth test the limiting density variance is at most the liminf of the finite variances by truncation. This also holds for Schwartz tests by the uniform local second moment bound and summable cube sup norms. Consequently

```math
\int g\,dS\le\liminf_L\int g\,dS_L
```

for each nonnegative smooth compactly supported frequency test $`g`$, by applying the variance statement to inverse Fourier transforms of smooth square-root approximations from below. For example use $`g^2/(g+\epsilon)`$ as the approximating square. The measures have locally bounded mass by fixed Fourier bumps, uniformly even for translates by modulation. Approximation also gives the inequality for the nonnegative lower semicontinuous weight $`y`$, including at zero. This proves $`e\le e_*`$.

### A4. Recovery without forcing a periodic cut through the particles

Take **any** stationary competitor of finite specific energy as in Section 2. Choose a small fixed $`\delta>0`$. On the unit cube choose smooth real functions $`\chi,\zeta`$ with $`\chi^2+\zeta^2=1`$, $`\chi=1`$ except in a strip of width $`\delta`$ and $`\chi=0`$ in a smaller boundary strip. Use cosine and sine of a smooth angle, and scale by $`L`$ to get $`\chi_L,\zeta_L`$. Embed the one-particle torus space isometrically by

```math
f\mapsto(\chi_L f,\zeta_L f)
```

into the direct sum of the infinite space (zero extension) and an auxiliary torus. Pull back the product of the competitor and a bounded-momentum translation-invariant free Slater state of density exactly $`\rho`$ on that torus. Both factors are even. This gives a normal torus trial state, since only a bounded cube of the first state is used. It has mean density exactly $`\rho`$. The kinetic energy per volume is at most $`K+O(\delta)+O_\delta(L^{-2})`$ by the product rule and constant component densities. The boundary strip contributes at most $`O(\delta)+O_\delta(L^{-2})`$ per total volume, with constants allowed to depend on the competitor.

Here are details for the interaction. Write $`b_L=\chi_L^2`$, $`C=P-\rho^2 dx`$ and let $`\gamma,\gamma_f`$ denote the two one-particle kernels. The trial distinct-pair density minus $`\rho^2`$ is the pullback of $`C`$ multiplied by $`b_L(x)b_L(y)`$ plus exchange terms

```math
-\zeta_L(x)^2\zeta_L(y)^2|\gamma_f(x,y)|^2
 -2\chi_L(x)\chi_L(y)\zeta_L(x)\zeta_L(y)
 \operatorname{Re}\operatorname{tr}(\gamma(x,y)\gamma_f(y,x)).
```

Kernel squares here use spin Hilbert–Schmidt norm. This follows by expanding the four fields, retaining equal numbers of creators and annihilators in each factor. Each exchange term costs $`O(\delta)`$ per volume against $`w_{\rm per}`$ or against the smooth torus kernel with coefficients $`y(k)`$ and zero mean. Indeed both kernels $`\gamma`$ have row squared integral at most $`\rho`$ by $`0\le\gamma\le1`$ and pointwise norm at most $`\rho`$ by positivity. The smooth interaction is uniformly bounded by the reciprocal sum, $`w_{\rm per}`$ has bounded integral and one spatial argument must be in the strip.

For the short term, the main piece with $`C`$ therefore gives its bulk value up to $`O(\delta)+o_L(1)`$ since $`w`$ has fixed range, $`\int w\,d|C|<\infty`$, and the mask vanishes near seams. The negative quadratic background term is bounded above using $`\mathbb E M^2\ge(\rho V)^2`$. For the smooth term add the density diagonal back to $`C`$. This replaces the trial covariance, up to the exchange terms and a diagonal $`\rho(1-b_L^2)`$ of specific mass $`O(\delta)`$, by the masked bulk covariance. Its contribution before the factor one half is

```math
\int T_L(q)S(dq),\qquad
 T_L(q)=\sum_{n\in\mathbb Z^3\setminus\{0\}}
 y(2\pi n/L)\,|\widehat b(2\pi n-Lq)|^2,\qquad b=\chi^2
```

with $`\widehat b`$ the ordinary transform of the unit-cube function extended by zero. Parseval for the Fourier series of the modulated mask gives total weight $`\int b^2`$ including the discarded zero mode. At each $`q\ne0`$, $`T_L(q)\to y(q)\int b^2`$ by rapid decay of the mask transform. More explicitly for every $`p`$,

```math
T_L(q)\le C_{\delta,p}|q|^{-2}(1+|q|)^{-p}.
```

Indeed $`|q|/|2\pi n/L|\le 1+|2\pi n-Lq|/(2\pi)`$ and $`(1+|q|)/(1+|2\pi n/L|)\le1+|2\pi n-Lq|`$ for $`L\ge1`$. The squared transform absorbs all resulting powers in a uniformly summable translated lattice sum. This majorant is integrable for large $`p`$ by finite field energy near zero and uniform mass bounds on translates of a frequency cube elsewhere. Thus the smooth positive term has limsup at most its bulk value plus $`O(\delta)`$.

Finally $`\operatorname{Var}(M)/V^2=o_L(1)`$ at fixed $`\delta`$. The masked covariance contributes $`\int|\widehat b(-Lq)|^2 S(dq)\to0`$ since there is no zero atom, and the remaining diagonal and exchange costs are $`O(V)`$ before division by $`V^2`$. These estimates give trial energies per volume at most $`e+O(\delta)+o_L(1)`$.

### A5. Fixed-density comparison and absence of missing energy

The trial is gauge invariant. Let $`p_M`$ be its number weights and decompose into normalized sector states. For some $`\epsilon_L\downarrow0`$ the sectors $`|M/V-\rho|>\epsilon_L`$ have total weight tending to zero and their weighted $`(M/V)^2`$ tends to zero, by the variance estimate. The potential lower bound in Section 2 therefore allows their removal at a cost $`o(1)`$ in the upper bound. On the retained sectors the weighted kinetic and absolute potential energies per volume are bounded, by the same positive decomposition. Dilate each retained torus to volume $`M/\rho`$. Kinetic energies scale by the inverse squared length ratio and Ewald energies by the inverse length ratio, including the regular part. Hence the weighted specific energy changes by $`o(1)`$. Every such sector now has specific energy at least $`e_*-o(1)`$ by the definition of the canonical lower limit. This proves $`e_*\le e+O(\delta)`$, and $`\delta`$ is arbitrary.

Applied to the limit in Section 3 this gives equality. All three positive terms converge individually by lower semicontinuity. In particular, the $`y\,dS_L`$ integral has no missing mass in the infrared or ultraviolet. To see this use compact annular cutoffs $`0\le f\le1`$ approximating the full limiting integral from below. Lower semicontinuity for $`fy`$ and convergence of the totals bound the limsup of the complementary integral by $`\int(1-f)y\,dS`$.

### A6. Intrinsic neutral commutator

The kinetic commutator just differentiates smooth smearings. For the short part take the commutator with the distinct-pair multiplication operator on a fixed region containing the supports and their interaction neighborhood. Pairs outside it commute. This defines the limiting short form by local trace convergence and energy truncation. For detail let $`D`$ be a fixed cube large enough and $`W_D`$ its nonnegative short pair sum. The expectations of $`W_D`$ converge by the short-energy equality and truncation (one can majorize it by the ordered sum with first coordinate in $`D`$, whose expectation converges exactly by stationarity, then use lower semicontinuity on the difference). This also works with a slightly larger cube. Bounded truncations of $`W_D`$ converge in expectation by local trace convergence. The high-occupation and near-collision parts are uniformly integrable in the limit. For example subtract those parts from $`W_D`$ and apply positive truncation to the complement. The same uniform integrability holds with an inserted polynomial $`A`$ on both sides. Indeed for an annihilation field $`\psi_s(x)`$ commute the two annihilators through $`A`$ by the CAR. Besides $`A\psi_t(y)\psi_s(x)`$ one gets bounded smooth coefficients multiplying bounded polynomials times one or zero annihilators. After squared norms and integration against $`w`$, these terms are bounded by constants times the local number plus one, with near-collision coefficient bounded by $`C\int_{|z|<r}w(z)dz\to0`$. A local number cutoff commutes with $`A`$ when $`D`$ contains its supports, and the local numbers have bounded second moments. On bounded occupancy and away from collisions the pair operator is bounded. Cauchy–Schwarz for the positive form now passes the commutator with $`B`$ as well.

For the long part first use real even smooth annular frequency cutoffs $`f`$ and kernel with transform $`fy`$. In infinite space form the commutator of the corresponding density quadratic with density centered at $`\rho`$. It has an absolutely convergent local expectation, since the kernel is Schwartz, local number moments are bounded and the density commutator is supported on the smearings. More explicitly, in the torus expression each term is an anticommutator after pairing $`k,-k`$, of $`n_{-k}`$ with $`[n_k,A]`$, multiplied by $`fy/(2V)`$. On any bounded spatial region convergence follows by local trace convergence and number truncation. The distant region is uniformly negligible by periodization of the Schwartz kernel, also after multiplication by a smooth smearing in the compact variable. For example expand the kernel on each pair of unit cubes in a smooth Fourier series after inserting enlarged smooth cube cutoffs. The absolute coefficient sums are bounded by any inverse power of the cube separation using finitely many derivatives. Each localized density factor has bounded second moment and its commutator with a smooth polynomial is bounded by the CAR. These bounds also justify centering and passage on local cubes.

### Uniform removal of the smooth-field cutoff

The estimate must keep distinct density modes orthogonal **before** taking absolute values. Write $h=1-f$ with $0\le f\le1$, and use the GNS vector $\Omega_L$ of the translation-invariant state (equivalently the Hilbert–Schmidt vector of its square root). With $n_k$ as above, translation invariance gives

$$\langle n_k\Omega_L,n_p\Omega_L\rangle
 ={\bf1}_{k=p}V^2S_L(\{k\})\qquad (k,p\ne0).$$

Let $C_k=[n_k,A]$. In the term $\langle B^*n_{-k} C_k\rangle$ move the density to the far left. The commutator with $B^*$ gives an error bounded in the sum by

$$C_{A,B} V^{-1}\sum_{k\ne0} h(k)y(k)\min(|k|^2,1).$$

Indeed each commutator has norm bounded by a constant times $\min(|k|,1)$. To see this, in each number-preserving monomial replace the multiplier $e^{-ikx}$ by $e^{-ikx}-1$, since the commutator with total number vanishes. The Leibniz rule replaces one test spinor at a time and the CAR bound is its one-particle norm. In the other term $\langle B^* C_{-k} n_k\rangle$ the density is already outside, on the right. The same argument below applies by adjunction.

For completeness, choose a fixed cube containing the supports in its interior, independent of the torus. Expand each modified test spinor in the normalized Fourier basis of this cube, extended by zero outside. For annihilators use the conjugate phases appropriate to antilinearity. Thus

$$ C_k=\sum_{\ell}c_\ell(k)A_\ell,\qquad
 |c_\ell(k)|\le C_m(1+|\ell|)^{-m}\min(|k|,1)(1+|k|)^m. $$

Here $\ell$ includes a finite spin and placement label. The operators $A_\ell$ have a uniform norm bound by CAR. For an even integer $m>3$ the coefficient estimate follows by integrating the compactly supported product against the basis using $(1-\Delta)^{m/2}$. For small $k$ every differentiated product retains at least one power of $|k|$ by subtraction or differentiation. No momentum lattice of the large torus enters this fixed-cube expansion.

For a single placement and mode, orthogonality gives exactly

$$\left\|V^{-1}\sum_{k\ne0}h(k)y(k)\overline{c_\ell(k)}\,n_k\Omega_L\right\|^2
=\int h^2y^2 |c_\ell|^2\,dS_L
\le C'_m(1+|\ell|)^{-2m}\int h y\,dS_L.$$

Use $\sup_{k\ne0}y(k)\min(|k|^2,1)(1+|k|)^{2m}<\infty$, from the smooth compactly supported smearing. Pair this vector with $B^* A_\ell\Omega_L$ and sum the absolutely summable bounds over $\ell$. Conjugating the placement coefficients for a right-hand density gives the same estimate. Overall, the omitted form is bounded by

$$C\left[\left(\int h y\,dS_L\right)^{1/2}
+V^{-1}\sum_{k\ne0} h(k)y(k)\min(|k|^2,1)\right].$$

For an increasing annular exhaustion the second term vanishes in the iterated limit by Riemann sums and rapid decay. The first does require **no loss of smooth energy**. Section 5 gave convergence of the total $y$ integrals and Section 3 gave the lower bound on every compact annular part. Subtracting gives $\limsup_L\int(1-f)y\,dS_L\le\int(1-f)y\,dS$, which tends to zero by finite energy. The same estimate holds for any sequence of annular cutoffs tending to one with values in [0,1]. Thus the compact-cutoff limit defines a unique intrinsic form. No termwise Cauchy–Schwarz over the torus momenta is used.

The scalar sector terms commute. For a canonical ground vector, $A$ preserves particle number and $\langle A^*[H_L,A]\rangle=\langle A^*(H_L-E_L)A\rangle\ge0$. Averaging and taking the proved limit gives the asserted inequality.
