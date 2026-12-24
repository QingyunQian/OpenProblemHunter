# Neutral local ground states of periodic quantum jellium without a residual electric field

Construction and ground-state criterion in the question. I take periodic neutral samples, with translation averaging. Symmetry breaking at fixed density remains open.

At any positive density there is a locally normal thermodynamic limit minimizing the stationary Coulomb energy density. On smooth number-preserving local CAR polynomials it satisfies the ground-state commutator inequality with the unscreened interaction. Control of the zero-frequency end is obtained from a density-preserving recovery construction.

## 1. Convention and theorem

Take cubes of volume $`V=L^3=N/\rho`$ with periodic boundary, Laplacian kinetic energy $`-\Delta/2`$ and zero-mean Ewald Green function with the regular part at zero included with coefficient $`N/2`$. Use spin multiplicity two. In every sector on a given torus the background cancels the mean charge in that sector. The zero Fourier mode is removed. At fixed density the regular-part choice is immaterial in the limit.

Take translation-averaged canonical ground states along a subsequence realizing the lower limit $`e_*`$ of their energies per volume. We will get local trace-norm convergence on a further subsequence to a stationary, gauge-invariant, locally normal state of density $`\rho`$. Its specific energy equals $`e_*`$ and is minimal over stationary states at this density. For every neutral polynomial $`A`$ in creation and annihilation operators smeared by smooth compactly supported spinors,

```math
{\cal D}(A,A)\ge0,\qquad
 {\cal D}(B,A)=\lim_L\langle B^*[H_L,A]\rangle_L.
```

Crucially the form is defined intrinsically from the limit state below. The finite-volume inequality alone would not do this. The algebra is number preserving, so particle sectors are not compared in the local test.

## 2. A positive decomposition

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

## 3. Compactness and lower bound

Plane-wave Slater states filling bounded momenta give a uniform upper bound. Their ordered pair density is at most $`\rho^2`$ and $`\langle n_k^* n_k\rangle\le N`$ for $`k\ne0`$, by the projection formula. The reciprocal Riemann sum of $`y`$ divided by $`V`$ is bounded, including at zero by lattice shells. Thus the three positive terms per volume in Section 2 are bounded separately.

Translation invariance gives bounded expected Neumann kinetic energy and number on each fixed cube. Their sum has compact resolvent on local fermionic Fock space, by the one-particle spectral decomposition. Spectral truncation therefore gives trace-norm compactness of the local density matrices (the trace-norm tail including cross terms is bounded by twice the square root of the discarded probability plus that probability). For a diagonal exhaustion take a consistent limit. The short pair term controls the second moment of the local number by covering a cube by finitely many subcubes on whose differences $`w\ge1`$. Thus the density passes to the limit. The kinetic and short terms are lower semicontinuous by positive truncation, averaging the first position against a fixed smooth probability test for the latter.

Use $`S_L=V^{-2}\sum_{k\ne0}\langle n_k^*n_k\rangle_L\delta_k`$ in these fixed-number stationary states. For each compactly supported smooth test the limiting density variance is at most the liminf of the finite variances by truncation. This also holds for Schwartz tests by the uniform local second moment bound and summable cube sup norms. Consequently

```math
\int g\,dS\le\liminf_L\int g\,dS_L
```

for each nonnegative smooth compactly supported frequency test $`g`$, by applying the variance statement to inverse Fourier transforms of smooth square-root approximations from below. For example use $`g^2/(g+\epsilon)`$ as the approximating square. The measures have locally bounded mass by fixed Fourier bumps, uniformly even for translates by modulation. Approximation also gives the inequality for the nonnegative lower semicontinuous weight $`y`$, including at zero. This proves $`e\le e_*`$.

## 4. Recovery without forcing a periodic cut through the particles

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

## 5. Fixed-density comparison and absence of missing energy

The trial is gauge invariant. Let $`p_M`$ be its number weights and decompose into normalized sector states. For some $`\epsilon_L\downarrow0`$ the sectors $`|M/V-\rho|>\epsilon_L`$ have total weight tending to zero and their weighted $`(M/V)^2`$ tends to zero, by the variance estimate. The potential lower bound in Section 2 therefore allows their removal at a cost $`o(1)`$ in the upper bound. On the retained sectors the weighted kinetic and absolute potential energies per volume are bounded, by the same positive decomposition. Dilate each retained torus to volume $`M/\rho`$. Kinetic energies scale by the inverse squared length ratio and Ewald energies by the inverse length ratio, including the regular part. Hence the weighted specific energy changes by $`o(1)`$. Every such sector now has specific energy at least $`e_*-o(1)`$ by the definition of the canonical lower limit. This proves $`e_*\le e+O(\delta)`$, and $`\delta`$ is arbitrary.

Applied to the limit in Section 3 this gives equality. All three positive terms converge individually by lower semicontinuity. In particular, the $`y\,dS_L`$ integral has no missing mass in the infrared or ultraviolet. To see this use compact annular cutoffs $`0\le f\le1`$ approximating the full limiting integral from below. Lower semicontinuity for $`fy`$ and convergence of the totals bound the limsup of the complementary integral by $`\int(1-f)y\,dS`$.

## 6. Intrinsic neutral commutator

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

## Context and sources

The [B19 question](https://open-quantum-problems.vercel.app/p/B19) and [Csirik's energy theorem](https://arxiv.org/abs/2610.20910) give context. My argument concerns periodic canonical states, using a smooth CAR embedding with an auxiliary seam gas, followed by comparison across particle sectors. Related [PC-4304 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/5654) used a classical crystallization hypothesis for positional localization. Here no crystallization input is used.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4302) · [Source 1](https://open-quantum-problems.vercel.app/p/B19) · [arXiv 2610.20910](https://arxiv.org/abs/2610.20910)
