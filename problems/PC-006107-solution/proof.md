# Entropy-driven registration in a constrained-row model with bounded slip

Here “slider” denotes the disordered registry branch with bounded local slip. Hard constraints impose the rows and mean pitch at capacity. The relaxed modulus is an equilibrium derivative. It does not imply a continuous path through every offset.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9303#issuecomment-8110407065) discusses the limitation and motivates this revision.

I give an existence example in **two dimensions**. It uses identical point particles with the ordinary configurational integral over a cylinder, divided by the factorial of the particle count. The particles are unlabelled. Hard pair exclusions at capacity enforce rows and a mean pitch even though individual spacings fluctuate. The allowed sets have full dimension and positive Lebesgue volume. Typical horizontal nearest-neighbor distances in the sliding phase have a continuous spread. Removing the potential gives an ideal gas.

The cost of the construction is a deliberately structured **anisotropic hard interaction of infinite range** at a commensurate density. It energetically excludes many relative separations, including a periodic set in each coordinate. Its preferred orientation and length scales are explicit, as in an anisotropic crystal model. It is not a short-range inverse design. It makes no assertion about spontaneously selecting an axis with isotropic forces, the phase diagram at other densities, or the low-temperature competition in the original stealthy system. These distinctions matter when interpreting the [open questions of Zhang, Stillinger and Torquato, p. 11](https://arxiv.org/pdf/1508.04728).

At high but finite temperature the equilibrium state is nonperiodic and hyperuniform, with independent local fluctuations, disordered row registry, long-range orientation and zero relaxed shear modulus for sliding along the rows. At low temperature the shifts register. There is a first-order transition with a computable entropy advantage of the slider at coexistence. The proof sums over the full configuration space, including mixed stacks.

**Correction to the first version.** In the [earlier constrained-row model](guided.md) the slider diagnostics would already hold if the pair potential were removed. That calculation answers a narrower question about binding and phase selection given the constraints. None of its constraints on single particles are used below.

## 1. A single pair potential

Fix $`a,b>0`$. Choose $`0<v<b/4`$, $`0<w<a/16`$ and

```math
2w<r<R<a/2-w,\qquad R-r>2w .
```

Use positive constants $`\kappa,K,E`$ with $`E<\kappa w^2/6`$. Write $`d_c(t)=\operatorname{dist}(t,c\mathbb Z)`$. For a relative displacement $`(x,y)`$ assign **infinite** energy in any of these three cases.

| Region | Forbidden separations |
|---|---|
| all pairs | $`d_b(y)>v`$ |
| $`\lvert y\rvert\le v`$ | $`d_a(x)>w`$ or $`\lvert x\rvert\le w`$ |
| $`\big\lvert\lvert y\rvert-b\big\rvert\le v`$ | $`r<d_a(x)<R`$ |

On the allowed set use the following finite part,

```math
V_f(x,y)=
 K y^2\,\mathbf 1_{\{|y|\le v,\ \left||x|-a\right|\le w\}}
 +(-E+\kappa x^2)\mathbf 1_{\{\left||y|-b\right|\le v,\ |x|\le r\}} .
```

Boundaries of intervals are immaterial to the integral. This is a function of pair **differences only**. It is outside the stealthy family. A hard wall is an excluded set rather than a bounded Fourier-space energy. Even the finite part, taken by itself, is nonzero and compactly supported in real space and so cannot have a Fourier cutoff. Equivalently the bounded Mayer function $`e^{-\beta V}-1`$ for the actual interaction has jumps and arbitrarily high frequencies. A compactly supported Fourier distribution would invert to a smooth function. Below we also check that the **state** is non-stealthy.

Take $`MN`$ particles in

```math
x\in\mathbb R/(Ma\mathbb Z),\qquad 0\le y\le (N-1)b+v ,
```

with $`M\ge4`$. Use the shortest horizontal image. The limits have $`N/M`$ tending to a positive finite constant. Only an ordinary flat container is used. Average its origin to obtain a stationary bulk state. The limiting density is $`1/(ab)`$.

### Deriving the rows and their fluctuations

A finite collection whose pair differences obey $`d_b(y)\le v`$ has all its phases modulo $`b`$ in an arc of length at most $`v`$. Lift about one reference into $`[-v,v]`$. All lifted differences are at most $`2v<b-v`$, so their absolute values must be at most $`v`$. Hence the particles can be sorted into integer levels $`j`$ with $`y=jb+u`$ and the *total* range of $`u`$ at most $`v`$. The container permits at most $`N`$ levels since $`Nb-v>(N-1)b+v`$. Distinct levels are more than $`v`$ apart. Within one level apply the same argument to $`x`$ modulo $`a`$. The exclusion at $`\lvert x\rvert\le w`$ leaves at most one particle per integer horizontal slot modulo $`M`$.

Thus **equality of the particle count with the capacity** forces $`N`$ consecutive levels of $`M`$ particles each. This uses the repulsive part of the pair law. Vacancies and interstitials are not omitted from the integral by fiat. That same argument shows that a particle has at most one attractive partner on either side vertically, so the energy is stable (at least $`-E`$ per particle). Conversely the product neighborhoods constructed below are full dimensional, despite saturation of the count. Offsets near half a horizontal period between levels, heights strictly inside $`(0,v)`$ and small independent horizontal displacements provide one example.

Number the levels $`0,\ldots,N-1`$. In one level let $`s`$ be the first phase of the occupied short arc, and $`i_*`$ the slot realizing it. Apart from null sets the coordinates are uniquely

```math
x_i=s+ia+\xi_i\pmod{Ma},\qquad
0\le s<a,\quad \xi_{i_*}=0,\quad 0\le\xi_i\le w\quad(i\ne i_*).
```

The zero defines the origin $`s`$ of a coordinate chart, not a fixed position. Its Jacobian is one. With indistinguishable particles, this sorting removes the factorial exactly. Each level contributes a reference volume $`aM w^{M-1}`$ and, after normalization, an independent uniform $`s`$, uniform $`i_*`$, and $`M-1`$ independent uniform displacements. Cyclic relabeling when $`s`$ wraps preserves all integrals. The horizontal nearest neighbors are precisely the pairs in the first finite well.

### The heights factor out

The height variables enter only through their common range, the end walls and the sum of $`K(u_i-u_{i+1})^2`$ on each horizontal ring. These rings are invariant under cyclic relabeling. With $`\mu_v`$ uniform probability on $`[0,v]`$, put

```math
S_\beta(u,u')=e^{-\beta K(u-u')^2}\quad\text{on }L^2(\mu_v),\qquad s_\beta=\|S_\beta\|.
```

The height integral $`Z_y`$ lies between

```math
Y_0=v^{MN}(\operatorname{Tr}S_\beta^M)^N
\quad\text{and}\quad
2MN\, e^{2\beta K v^2}Y_0 .
```

For the lower bound use all $`u`$ in $`[0,v]`$. For the upper bound choose one of $`MN`$ minima and integrate its value in $`[-v,v]`$ (the bottom and top rows force this bound). Ignore wall clipping of the other variables. They occupy an interval of length $`v`$ above this minimum. Fixing the minimum in its ring instead of averaging over that coordinate costs at most $`e^{2\beta K v^2}`$ by changing two bonds.

The height log integral per particle tends to $`\log(vs_\beta)`$. The Gaussian operator is compact, positive semidefinite by its Fourier representation, and has a simple positive top eigenfunction by strict positivity of the kernel. The trace statement follows by factoring out the top power and using summability of the squared eigenvalues. If the common minimum and its index are specified, every interior ring apart from a possible marked one has exactly this cyclic transfer law modulo translation. The chance that any fixed bulk window contains the marked row vanishes by symmetry among interior rows. Long powers of $`S_\beta`$ therefore give independent stationary Markov chains in different rows, up to the common origin. If $`\psi`$ is the normalized positive top eigenfunction, the invariant measure is $`\psi^2d\mu_v`$ and the transition law is $`S_\beta(u,u')\psi(u')d\mu_v(u')/(s_\beta\psi(u))`$. Correlations decay exponentially by the spectral gap. This part of the energy is active in **both** phases. The allowed height motion is extensive and has a nonzero variance.

## 2. Exact bulk free energy and phase selection

Use units $`k_B=1`$. Write $`\delta`$ for the difference of the next and current $`s`$ reduced to $`[-a/2,a/2)`$. The reference increments have independent Haar measure $`d\delta/a`$ because the stack has open ends. For each adjacent pair of rows the values of $`d_a(x)`$ over all cross pairs differ by at most $`2w`$. Since the interval $`(r,R)`$ is forbidden, one has either

* **inactive**, with all values at least $`R`$, or
* **active**, with all values at most $`r`$.

In the first case there is no vertical binding energy. Given the row ranges $`\rho,\rho'`$ the set of admissible increments is an arc of length $`a-2R-\rho-\rho'`$. Indeed the extreme offsets are $`-\rho`$ and $`\rho'`$ and the forbidden intervals for the various differences overlap. Thus its Haar probability lies between $`p_0=1-2(R+w)/a>0`$ and 1. In the active case the extreme conditions give the interval

```math
-r+\rho\le\delta\le r-\rho'.
```

There is exactly one matching of the nearby slots in the next row, a cyclic shift. Its energy is

```math
-ME+\kappa\sum_{i=0}^{M-1}(\delta+\xi_i'-\xi_i)^2 .
```

One can unwrap the phase path, cyclically shifting the slots of each row when necessary. This removes all permutations on active runs. The product reference law including the uniform minimum indices, the ring energies and all range restrictions are unchanged, at each fixed set of increments. This is why we can integrate in the unwrapped coordinates below.

Factor the ideal row volumes and $`Z_y`$ from the partition function, leaving the normalized horizontal integral $`Z_x`$. With $`\mu_w`$ uniform probability on $`[0,w]`$ define

```math
T_\delta(x,x')=e^{-\beta\kappa(\delta+x'-x)^2}
\quad\text{on }L^2(\mu_w),\qquad
\lambda=\|T_0\|,\quad H(\beta)=\beta E+\log\lambda .
```

Then

```math
\boxed{\displaystyle
\lim\frac{\log Z_{MN}}{MN}=
 \log(wv)+\log s_\beta+\max(0,H(\beta)).}\tag{1}
```

The convention here is the configurational integral with lengths in fixed units. Momentum factors give the same additive term for both phases.

### Two transfer estimates

For $`\beta>0`$, define $`\eta(\delta)=\|T_\delta\|/\lambda`$. We need

```math
0<\eta(\delta)\le1,\qquad \eta(\delta)<1\text{ if }\delta\ne0.
```

Fourier representation of the Gaussian and Cauchy–Schwarz imply

```math
|\langle f,T_\delta g\rangle|^2
\le\langle f,T_0 f\rangle\langle g,T_0 g\rangle .
```

Both factors use the same strictly positive Gaussian Fourier weight, with a phase $`e^{ik\delta}`$ in the bilinear form. Equality at the top norm would require both normalized vectors to be multiples of the same positive top eigenfunction of $`T_0`$. Its Fourier transform is nonzero near zero. The phase cannot be constant there for $`\delta\ne0`$. Compactness ensures the norm is attained. The norm is continuous in $`\delta`$ by continuity of the kernel.

For a run of $`l`$ active bonds first ignore the active interval tests and use fully independent, **unmarked** uniform displacements. Each column integral obeys

```math
\begin{aligned}
I&=\langle1,T_{\delta_1}\cdots T_{\delta_l}1\rangle\\
 &\le\lambda^l\min\left(j,\prod_{m=1}^l\eta(\delta_m)\right),
\qquad j=\langle1,T_0 1\rangle/\lambda<1 .
\end{aligned}
```

The product bound follows from operator norms. The other follows from the bilinear inequality for $`l=1`$, and for longer runs by bounding each end vector norm by $`\sqrt{\lambda\langle1,T_0 1\rangle}`$. Strictness uses nonconstancy of $`T_0 1`$. At zero increments we have
$`I\ge c\lambda^l`$ with $`c=|\langle1,\psi_0\rangle|^2>0`$ for the unit top eigenfunction $`\psi_0`$ of $`T_0`$, by positive semidefiniteness.

There are $`M`$ columns. Restoring one marked minimum per row changes the log of the product integrand by at most $`C(l+1)`$ at fixed $`\beta`$. This estimate compares with the unmarked integral **after dropping the interval tests**. Replacing a coordinate by zero changes at most two bounded quadratic bond energies since all increments are in $`[-a/2,a/2]`$. The same bound in the opposite direction holds whenever the tests hold uniformly, in particular near zero increments. Averaging over marks preserves both estimates. This step avoids assuming that the individual horizontal fluctuations are independent under the exact row law.

### Summing over patterns

The all-inactive contribution $`Z_0`$ is between $`p_0^{N-1}`$ and one. For any given set of $`k>0`$ active bonds, the bounds above, with inactive probabilities replaced by 1, give

```math
Z_{\rm pattern}\le C_1^k e^{MkH}.
```

Here and below constants are finite at each fixed positive $`\beta`$ and independent of $`M,N`$. For the all-active lower bound take $`|\delta|\le a/M`$ at every step for sufficiently large $`M`$. The interval tests hold uniformly, and changing these increments to zero changes the total log weight by at most $`C_2N`$. Thus

```math
Z_x\ge \left(\frac{2}{M}\right)^{N-1} c^M e^{M(N-1)H-C_3 N}.
```

Together with the inactive lower bound and summing the upper bounds over the binomial choices, this proves (1).

We need a stronger estimate for the actual slider state. In a fixed pattern discard all inactive probabilities incident to rows touched by active bonds, keeping the others. In $`Z_0`$ bound by $`p_0`$ from below all probabilities on that same set of edges **including** the would-be active edges. At most $`3k`$ edges are affected and the untouched factors integrate identically in numerator and denominator. Apply the geometric mean of the two bounds on $`I`$ and integrate the increments independently. At least one run supplies an interface factor. This gives

```math
\frac{Z_{\rm pattern}}{Z_0}\le
 j^{M/2} \left[C_4 e^{MH} D_M\right]^k,
\qquad D_M=\int_{-a/2}^{a/2}\eta(\delta)^{M/2}\,\frac{d\delta}{a}=o(1).
```

The last step follows by dominated convergence. For $`H\le0`$ the sum of these ratios is at most $`j^{M/2}\exp(C_4 N D_M)`$, exponentially small at fixed aspect ratio. Thus **every bond is inactive** with probability tending to one, even at equality for the open ends used here.

If $`H>0`$, for any fixed $`\epsilon>0`$ call a bond bad if it is inactive or has $`|\delta|\ge\epsilon`$. A bad bond costs at least $`M\min(H,-\log\sup_{|\delta|\ge\epsilon}\eta(\delta))`$ in the upper-bound exponent relative to the ideal all-active weight, using only the product estimate. Sum over at most $`3^{N-1}`$ choices of the three types, retaining a factor of at most $`\max(1,C_1)^N`$. Compared with the all-active lower bound, a positive fraction of bad bonds is exponentially unlikely in $`MN`$. Thus at a uniformly chosen bulk row and in every fixed window about it, neighboring levels register in the limit. This statement does not require the absence of defects everywhere in a finite crystal.

### Temperature and coexistence

At $`\beta=0`$, $`H=0`$ and $`H'(0)=E-\kappa w^2/6<0`$ by the mean squared difference of two uniforms. The log of $`\lambda`$ is convex, being the limit of $`l^{-1}\log\langle1,T_0^l1\rangle`$. The simple positive eigenvalue depends analytically on $`\beta`$ (the isolated resolvent projection has a convergent local Neumann expansion). The constant test function on a subinterval of length $`h`$ gives $`\lambda\ge (h/w)e^{-\beta\kappa h^2}`$, hence $`H`$ tends to infinity by choosing $`h`$ small. There is a unique positive zero $`\beta_c`$ and $`H'(\beta_c)>0`$ by convexity and strict negativity at an earlier point.

The common part of (1) is smooth. The crystal has lower energy by $`H'(\beta_c)`$ per particle and the slider has higher entropy by $`\beta_c H'(\beta_c)`$ per particle. These are bulk differences. The width of the independent slide measure alone contributes only subextensive entropy. The extensive gain comes from the horizontal **particle fluctuations** released on unbinding.

Taking the one-sided limits to $`\beta_c`$ gives two equilibrium branches of the same free-energy density. More directly at equality, for any fixed fraction use a contiguous active run followed by inactive bonds. Take the same small-increment lower bound on the run and the uniform $`p_0`$ bound elsewhere. Its log weight relative to the factored measure is $`o(MN)`$, giving the same bulk pressure at every such fraction. The restricted active portion registers by the same bad-bond argument applied to that run, now with only the $`\eta`$ penalty. Contact costs do not change the bulk comparison. This is coexistence in the canonical free-energy sense, with the unrestricted open sample selecting the slider at equality. I do not assume a local DLR specification for the nondecaying exclusion.

## 3. Order and response

### Local law

In the all-inactive ensemble, integrating the phases reweights the independent reference rows by the product of the arc lengths divided by $`a`$. Each such factor depends only on neighboring ranges and lies in $`[p_0,1]`$. By conditioning on the other rows,

```math
\Pr(\rho\le w-\varepsilon)\le
 p_0^{-2}(1-\varepsilon/w)^{M-1}\qquad(0<\varepsilon<w).
```

Thus each range tends to $`w`$. Given a range and the slots realizing its minimum and maximum, the remaining displacements are independent uniforms between the two extremes. This follows from the constant density on the original box and reweighting only by ranges. The extreme slots are uniformly distributed, so they disappear from fixed windows. In the limit horizontal displacements are independent uniforms on $`[0,w]`$, also independent of heights and phases. In particular the projected pitch is **not** fixed. The variance of the distance to the next particle in the same row is $`w^2/6`$.

The common phase of the first row is uniform. Given the ranges, successive phase increments are independent uniforms on their allowed arcs. Their limiting law is uniform on $`[R+w,a-R-w]`$ modulo $`a`$. These increments destroy registry at large row separation, since every nonconstant Fourier coefficient has modulus strictly below one. In a stationary bulk state there is a uniform overall vertical origin modulo $`b`$. Continuous independent horizontal noise rules out nonzero periods almost surely. For instance any translation symmetry must take one specified particle to one of the countably many others, and the resulting translation constraint on an additional independent horizontal coordinate has probability zero. The axes remain distinct at arbitrary distances. At $`(0,2\pi/b)`$ there is Bragg intensity since the height displacements occupy an interval shorter than half a vertical period. At $`(2\pi/a,0)`$ the row phases average out. For $`H>0`$, by contrast, the common horizontal phase and displacements in an interval of length $`w`$ guarantee nonzero Bragg order along this axis too. The normalized phasor sum has magnitude at least $`\cos(\pi w/a)`$ for any block in the infinite registered state, and the analogous vertical bound is $`\cos(\pi v/b)`$. These two noncollinear reciprocal directions give crystalline order.

### Hyperuniformity

For the ideal levels with the same phases and zero particle displacements, sequential Poisson summation in $`x`$ and $`y`$ leaves only the forward peak in $`|k_x|<2\pi/a`$, $`|k_y|<2\pi/b`$. Indeed for any Schwartz test function with Fourier support in this rectangle, summing the horizontal lattice keeps only its zero horizontal harmonic, independently of the shift, and summing the remaining vertical lattice keeps only the constant. This argument applies to every realization.

Write $`f(k_x)`$ for the characteristic function of the uniform displacement and $`g(k_y)`$ for that of a stationary height $`u`$. For two sites $`m`$ steps apart in one row put

```math
C_m(k_y)=\mathbb E e^{ik_y(u_m-u_0)}-|g(k_y)|^2 .
```

By the spectral gap of the reversible height transition,
$`|C_m(k_y)|\le \theta^{|m|}(1-|g(k_y)|^2)`$ for some $`\theta<1`$. The small-wavevector diffuse structure factor, excluding the forward peak, is therefore

```math
S(\mathbf k)=1-|f(k_x)g(k_y)|^2+
 |f(k_x)|^2\sum_{m\ne0}e^{ik_xma}C_m(k_y).
```

Indeed separate the diagonal, multiply all distinct-site terms first by the independent factor, then add back the covariance of distinct particles on the same row. This derivation also accounts for the dependence along the height chains. See [Gabrielli](https://arxiv.org/abs/cond-mat/0409594) for general displacement formulas.

The series converges absolutely and the result is $`O(|\mathbf k|^2)`$ in **all** directions. On the horizontal axis it is $`1-\operatorname{sinc}^2(k_x w/2)`$ with $`\operatorname{sinc} z=\sin(z)/z`$. Thus there is no stealth gap. To also see subextensive number variance directly, take a disk of radius $`L`$ in the stationary state. The Fourier transform of its indicator is $`2\pi L J_1(L|\mathbf k|)/|\mathbf k|`$. Outside a fixed small disk its squared modulus is $`O(L/|\mathbf k|^3)`$, by the standard Bessel bound. This is integrable against the diffraction measure there, which has uniformly bounded mass in unit disks. To see the latter, dominate the translated disk indicator by a translated nonnegative Schwartz function. In direct space its inverse transform has fixed rapidly decaying modulus and the autocorrelation has bounded mass in unit disks by minimum point separation. Near zero use the diffuse estimate, the preceding Bessel bound above $`1/L`$ and the area bound below $`1/L`$. The variance is $`O(L)`$. The variance formula here follows by integrating the translated indicator pair against the autocorrelation and subtracting the forward term. One can smooth the indicator first and pass to the limit, since boundaries have zero mean count.

### Bounded slip and zero relaxed shear modulus

Translating one bulk row horizontally within its slack keeps **all** pair energies unchanged. The two neighboring phase increments are almost surely interior points of their allowed arcs. Thus almost surely each individual layer has an interval of zero-cost displacements. A large rigid translation must encounter the infinite barrier r < dₐ(x) < R **before** entering a binding region. With fixed row fluctuations the inactive increment lies in [R+ρ, a−R−ρ′] up to exchange of the two ranges, and a middle row must respect the restrictions from both neighbors. For a = 32 and R = 8 an initial half-period increment has at most 8 slack in either direction, tending to 7 when both ranges approach w = 1. Continuous free sliding over a period is impossible.

For a thermodynamic test impose an end-to-end relative phase $`\Delta=\gamma b(N-1)`$ modulo $`a`$ and use the partition density with respect to Haar measure at $`\Delta`$. At fixed horizontal displacements in the unwrapped coordinates and fixed bond types the end density is the circular convolution of $`N-1`$ normalized increment densities. For an inactive bond this is a uniform density on an arc of length at least $`ap_0`$. Its nonconstant Fourier coefficients are bounded by $`\min(\theta_0,C/|n|)`$ at harmonic $`n\ne0`$, uniformly with $`\theta_0<1`$. This follows from the sinc formula by compactness for the finitely many small harmonics. In the all-inactive state the density tends to one with its first two derivatives tending to zero exponentially. Retain five factors for absolute summability with two derivatives and use $`\theta_0`$ for the rest.

For an active bond, completing the square gives a truncated Gaussian proportional to
$`\exp[-M\beta\kappa(\delta+\bar\xi'-\bar\xi)^2]`$
on its interval. The center lies at least $`r-2w`$ inside that interval. Its normalized height and total variation are $`O(\sqrt M)`$ for fixed positive temperature. Therefore every type has coefficients bounded by $`\min(1,C'\sqrt M/|n|)`$. Using just five factors now bounds the density and its first two derivatives by $`O(1+M^{3/2})`$, by splitting the sum at $`C'\sqrt M`$. The integration over the unwrapped row variables preserves these estimates, since it mixes the densities with their unconstrained weights. For $`H\le0`$ the exponential probability bound in Section 2 beats this polynomial and the $`O(N^2)`$ from differentiating in strain. Consequently

```math
\lim_{M,N}\partial_\gamma^2
\left[-\frac{1}{\beta MNab}\log Z_{MN}(\gamma b(N-1))\right]=0 .
```

This is **relaxed** shear parallel to the rows. The result concerns equilibrium response with phases equilibrated in the bulk.

## 4. Checks and scope

Take $`a=32,b=8,w=v=1,r=4,R=8,\kappa=1,K=1/4,E=0.075`$. The [program](planar.py) computes the horizontal transfer eigenvalue with 24, 48 and 96 Gauss–Legendre nodes. All give $`\beta_c\simeq9.555098`$, interface ratio $`j\simeq0.959765`$, latent heat $`0.035867`$ and entropy jump $`0.342711`$ per particle. The derivative is a centered difference. With 800 sets of shuffled points, the independent pair sum agrees with the classification and energy in the derived coordinates (520 allowed, 280 forbidden). The program also checks collocated pairs, small row displacements in the inactive sector, singular norms for nonzero offsets and the limiting twist law. For example, the limiting increment density has arc fraction $`p=1-2(R+w)/a`$. At even bond count $`n`$, the end density at twist zero is $`1+2\sum_{k\ge1}\operatorname{sinc}^n(\pi p k)`$. The second derivative of its negative log there is the analogous sum with an extra factor $`(2\pi k/a)^2`$ (and no constant term), divided by the density. This curvature in **offset**, before the strain conversion, falls from $`0.00457`$ at $`n=8`$ to $`3.22\times10^{-11}`$ at $`n=64`$. [The transcript](output.txt) starts with the separate guided control, then gives the free-particle tests. These are numerical diagnostics. The argument for (1) and the shear result use no numerical approximations.

With the interaction removed there is no ordering mechanism in the flat configurational measure. At the same density independent uniform positions give the ideal-gas limit, with $`S(\mathbf k)=1`$ off the forward peak. With the hard part alone one already gets separation into fluctuating rows at this filling. The finite wells give the interparticle height correlations, registry preference and temperature-driven entropy crossing. The construction is highly tuned. The hard part neither decays at large distance nor has finite energy for arbitrary separations. In particular this does not establish an example with a bounded short-range potential on free particles. The [earlier guided construction](guided.md) uses a finite-range potential but retains external constraints. Neither construction settles the isotropic crystal comparison of [Challenge 7642](https://github.com/OpenRSI-Foundation/physics-commons/issues/7642).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
