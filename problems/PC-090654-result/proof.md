# A cubic weak mass error and quadratic momentum error for a fixed continuum Fermi gas

Local Gibbs initialization for varying fields and an unconditional short-macroscopic-time estimate for nonconstant profiles of initially constant rest temperature. Assume sufficiently small positive rest fugacity and inverse temperature in a fixed compact subinterval of (0,1).

For sufficiently small positive rest fugacity and initially constant inverse temperature in a compact subinterval of (0,1), using the exact quantum pressure, the limiting upper errors against smooth tests are $`O(t^3)`$ in mass and $`O(t^2)`$ in momentum, uniformly up to time $`t`$ before shocks. The proof uses conservation of energy and a real stress tilt to bound growth of relative entropy without assuming local equilibration.

## Regime and claims

Use $`w(x)=\exp[-1/(1-|x|^2)]`$ on $`|x|<1`$, zero elsewhere. Put $`L=\varepsilon^{-1}`$ and $`\mathcal V=L^3`$. Take $`\beta`$ in a compact subinterval of $`(0,1)`$, velocities in a fixed bounded set and the rest fugacity $`z=e^{\beta\mu}`$ in a sufficiently small compact positive interval. All fields are as smooth as in the question. The smallness threshold below is independent of $`L`$. Use the state **exactly** as given in the question, writing its negative log before normalization as $`K`$.

I give details of the real thermodynamic perturbations since macroscopic stress concentration cannot be inferred from the scalar pressure alone.

## Static pressure lemma

Consider real small additive tilts of $`-K`$ by integrated densities, momenta, energies and the following stress, with bounded smooth macroscopic coefficients. Write $`P_i=-i\nabla_i`$. For a real vector test $`b`$ let $`B=\int b(x/L)\cdot p_x\,dx`$. Direct commutation gives

```math
L i[H,B]=\sum_i P_i^T(\mathrm{sym}\nabla b)(x_i/L)P_i
-\frac1{4L^2}\sum_i (\Delta\mathrm{div}\, b)(x_i/L)
-\sum_{i<j} L[b(x_i/L)-b(x_j/L)]\cdot\nabla w(x_i-x_j).
```

The gradients of tests are in macroscopic coordinates. In the pair term take the short periodic displacement. These forms are bounded in absolute value by $`C(H+\mathcal N)`$ on each particle sector. Indeed the count of all pairs in bounded range is controlled by the repulsion and number: partition into small cubes with $`w`$ bounded below within each cube, and use $`2n_i n_j\le n_i^2+n_j^2`$ over neighboring cubes. The same argument yields a uniform lower bound $`-C\mathcal N`$ for the tilted pair potential alone, even on any particle subset. The kinetic matrix remains uniformly elliptic.

The log partition function per volume converges to the spatial integral of the homogeneous log pressure density obtained by freezing the coefficients, replacing the pair difference by $`\nabla b\, (x_i-x_j)`$. The limiting function is twice continuously differentiable in the tilt strengths. The [detailed proof below](#details-of-the-static-pressure-lemma) includes the uniform finite-volume second derivative estimate for smooth data and specifies the estimates used for finite regularity. Here is a proof for these particular perturbations.

* Complete the one-body square as $`\frac12(P-A)^T M(P-A)+U`$ with real uniformly positive $`M`$, real vector potential $`A`$ and $`U`$ containing $`-\log z`$. The symmetric momentum convention gives exactly the anticommutator term. Expand the grand trace by permutation cycles, using magnetic Feynman–Kac on each unit imaginary-time strand. A cycle of length $`l`$ has factor $`2(-1)^{l-1}/l`$, since spins must agree on it. It has a closed diffusion path of length $`l`$ with generator $`\mathrm{div}(M\nabla)/2`$, a phase of modulus one and scalar weight bounded by $`(C\sup z)^l`$. Pair interactions are integrated between distinct strands at equal fractional times, including pairs in the same cycle. The diagonal free diffusion kernel at $`l\ge1`$ is uniformly bounded by the unit-time Gaussian bound and the semigroup property. This also gives finite traces with the stated small fugacity, using stability.
* In the connected expansion on cycles retain the self interactions. The tree interpolation formula for pair energies bounds the connected integrand by a sum over trees of products of absolute intercycle energies on tree edges times $`\exp(C\sum l_i)`$. Indeed the interpolation multiplies each intercycle energy by the minimum edge parameter along its tree path. This is an average of restrictions to the components above a threshold, keeping the self terms throughout. Stability on each such subset proves the bound. For a leaf of length $`l`$ and fixed parent length $`k`$, integrating its tree edge over the free rooted loop measure costs at most $`C l k`$: sum the strand pairs and at a given time use the bounded diagonal heat kernel and the fixed support volume. Removing leaves leaves a final root cost $`C\mathcal V`$. The degree factors sum over trees to $`(\prod l_i)(\sum l_i)^{m-2}`$ for $`m\ge2`$ cycles by Prüfer coding. Thus for total length $`n`$ the normalized absolute bound is at most $`C^n(\sup z)^n`$, by the cycle denominators, the $`1/m!`$, $`\sum_m n^m/m!\le e^n`$ and at most $`2^n`$ compositions. Single cycles obey the same bound. The power-series identity for the log therefore holds by convergence.
* At fixed lengths lift paths about the root. Bounded path excursions confine all roots in a connected term to a bounded neighborhood by the tree edges. Errors from large excursions tend uniformly to zero by bounded-time Gaussian diffusion tails and the same leaf integration (mark the exceptional loop as root). On bounded neighborhoods the coefficients converge with derivatives to frozen ones, uniformly in root position. To spell out the bridge limit, on either half of a fixed time loop its unnormalized bridge law is the diffusion law times the return kernel for the remaining time. Coefficients converge locally smoothly, so the diffusions converge by the stochastic differential equation with drift $`\mathrm{div} M/2`$ and covariance $`M`$. Positive-time kernels converge by interior parabolic compactness and this weak convergence. The Gaussian bounds control localization and exclude winding paths. The two halves give tightness by time reversal, and kernel products give the bridge finite-dimensional limits. The magnetic integral differs from its constant-coefficient version by a term tending to zero in probability on each half by the Itô isometry and the Stratonovich correction, with bounded return kernel. A constant vector potential has zero circulation on the lifted closed path. Root integration is then spatial averaging, followed by the summable bound.
* For the **frozen** integrals remove constant $`A`$ and use a linear change of coordinates by $`M^{1/2}`$ to fix the diffusion. The root volume factor is $`(\det M)^{-1/2}`$. Derivatives of the transformed smooth potentials are bounded with common compact support. Two derivatives of the tree formula cost at most polynomial factors in total strand count, replacing differentiated edge weights by the same type of bounded-support majorant. The exponential stability estimate persists. This proves the differentiability asserted above and permits higher fixed orders for the homogeneous equation of state.

Consequently derivatives at zero tilt converge by convexity and differentiability. The frozen expectations are the prescribed densities by thermodynamic differentiation and the constant boost. The rest pressure is the rest log density divided by $`\beta`$. At low fugacity the latter starts with $`2z(2\pi\beta)^{-3/2}+O(z^2)`$ with differentiated remainders. The map from fugacity and temperature to density and internal energy is locally invertible since internal energy per particle starts at $`3/(2\beta)+O(z)`$. One can choose a small compact thermodynamic box inside this regular domain.

For the stress the frozen expectation per volume contracted with $`\nabla b`$ is $`(nu\otimes u+p I):\nabla b`$. Indeed for a constant symmetric strain $`D`$ change physical coordinates by $`I+sD`$ in the homogeneous trace. Kinetic energy differentiates to $`-P^TDP`$, interaction to $`(Dr)\cdot\nabla w(r)`$, and the volume factor differentiates to $`\mathrm{tr} D`$. Equivalently this is the change of variables in the frozen loop integrals above. The rest result is $`p\,\mathrm{tr}D`$ and boosting adds $`nu^TDu`$. Antisymmetric parts vanish by radiality.

## Entropy estimate at initially constant temperature

Now keep just the **initial** $`\beta`$ constant. Define $`d_L(t)=\mathcal V^{-1}D(\gamma_{Lt}\Vert\gamma_0)`$. For any one of the integrated forms $`Y`$ above, the Gibbs variational inequality and the static lemma give

```math
\mathcal V^{-1}|\langle Y\rangle_t-\langle Y\rangle_0|
\le d_L(t)/s+C s+o_L(1)/s,\qquad 0<s<s_0 .
```

The last error can be taken uniform in $`s`$ by compact convergence of the convex log partition functions and convergence of the initial derivatives. This argument requires a tilt of the exponent, without commuting it past the Gibbs factor.

Unitary evolution preserves entropy, so $`d_L`$ is the change in the mean of $`K`$ per volume. Its term $`\beta H`$ is conserved. The remaining terms differentiate to an integrated momentum test by continuity and the displayed stress for a vector test, with fixed coefficients. Their combined initial expectation is zero since $`\gamma_0`$ commutes with $`K`$. These identities hold by sectorwise smooth commutation and energy-form bounds, then summation by the initial finite energy and number moments. Hence $`|d'_L|\le d_L/s+Cs+o_L(1)/s`$. Choosing $`s`$ proportional to $`\sqrt{d_L+\epsilon_L}`$ for a positive uniform error envelope $`\epsilon_L\to0`$ yields

```math
\sqrt{d_L(t)+\epsilon_L}\le \sqrt{\epsilon_L}+C't
```

up to a fixed short time independent of volume by a first-exit argument. The same optimization bounds the change of each integrated stress per volume by $`C(t+o(1))`$.

Integrating the momentum identity gives the initial value plus time times the exact frozen Euler flux functional, with limiting upper error $`O(t^2)`$. A smooth Euler solution has the same first two Taylor terms. Integrating the exact mass continuity equation against the gradient test then gives $`O(t^3)`$ for mass. More precisely for sufficiently small $`t`$ before shocks the limsup of the supremum over $`0\le s\le t`$ of the errors in the question obeys those bounds. This includes genuinely nonconstant smooth velocity and density. It leaves open the local-equilibrium replacement at later times and the full open class of temperature profiles.

## Context and sources

Nachtergaele and Yau establish the conditional program in the question. I use the loop and tree machinery of Poghosyan–Ueltschi for static pressure and apply it to the exact integrated momentum flux. The estimate uses only initial temperature constancy, not constancy of velocity or chemical potential. No earlier Commons solution was found.

[Proposal #5026](https://github.com/OpenRSI-Foundation/physics-commons/issues/5026) · [arXiv math-ph/0209027](https://arxiv.org/abs/math-ph/0209027) · [arXiv 0811.4281](https://arxiv.org/abs/0811.4281)

## Details of the static pressure lemma

Here are the uniform estimates underlying the cycle argument above. Write $a$ for a finite vector of **real** source strengths and $z_*=\sup z$. In a fixed box about zero set
$$
g_L(a)=L^{-3}\log\operatorname{Tr}\exp(-K+\sum_\nu a_\nu Y_\nu).
$$
For smooth profiles and sources with fixed bounds on derivatives (bounds on derivatives of $\log(z/z_*)$ for the rest activity), there are $a_0,z_0>0$ independent of sufficiently large $L$ such that for $0<z_*<z_0$,
$$
\sup_L \|g_L\|_{C^2(|a|\le a_0)}<\infty,\qquad
g_L(a)\longrightarrow\int_{\mathbb T^3}g_{\rm hom}(a;y)\,dy .
$$
The homogeneous log density uses the local coefficients at $y$ and linearizes the stress difference only in its spatial argument. We prove the stronger finite-volume derivative bound for smooth data. For $C^6$ data the limit, the smoothness in $a$ of the **limit** and first-derivative convergence suffice for the entropy argument, and follow without the finite-volume differentiation step.

### From the trace to closed paths

Write the one-body form in the exponent with minus sign removed as
$$
\tfrac12 P^T M P-\tfrac12(v^T P+P^T v)+U_0.
$$
At zero sources $M=\beta I,\ v=\beta u,\ U_0=-\log z+\beta |u|^2/2$. For general sources $A=M^{-1}v$ and $U=U_0-v^T M^{-1}v/2$. All coefficients other than the constant activity shift have bounded derivatives uniformly in volume. The pair kernel at zero is $(\beta(x/L)+\beta(y/L))w(x-y)/2$. Its perturbation is supported at distance at most one, bounded with all required derivatives by $C|a|$, by the integral mean value formula for the stress difference. Ellipticity persists on shrinking the box. For small cubes of comparable size let $m_i$ be the counts. The unperturbed pair energy is at least $c\sum_i(m_i^2-m_i)$, and the perturbation costs at most $C|a|\sum_i m_i^2$ by bounded coordination. This proves stability uniformly also on subsets.

Use the diffusion lifted to Euclidean space
$$
dX=\tfrac12(\operatorname{div}M)(X)\,dt+\sigma(X)\,dB,\qquad \sigma=M^{1/2}.
$$
The unit strand weight is $\exp(-i\int A\circ dX-\int U\,dt)$. Itô's product formula with an endpoint test gives generator $-\tfrac12(P-A)^T M(P-A)-U$, including the divergence term from Stratonovich conversion. Multiplying by the exponential of minus the integrated pair sum adds the potential by the ordinary product rule. The bounded smooth coefficients on each finite sector justify the kernel representation by uniqueness of the heat equation. Taking the antisymmetric trace inserts the signed permutation average. A permutation with $m_l$ cycles of length $l$ has multiplicity $n!/\prod_l(l^{m_l}m_l!)$ and spin multiplicity $2^{\sum m_l}$. Concatenating its strands gives independent closed diffusion paths before weighting, with interactions between positions at times $r+t,s+t$ for integer strand starts and $0\le t\le1$. Include distinct strands on the same path once.

For precision let $B_i$ be the integrated self interaction of path $i$ and $V_{ij}$ the complete interpath sum. For each labeled tree $T$ on $m$ paths the contribution to the connected factor is
$$
 e^{-\sum B_i}\int_{[0,1]^{m-1}}
 \prod_{ij\in T}(-V_{ij})\,
 \exp\!\left[-\sum_{i<j}w_{ij}^T V_{ij}\right]\,d\mathbf t,
 \qquad w_{ij}^T=\min_{e\in[i,j]_T}t_e .
$$
For one path take the empty tree. To verify the identity start with all paths separate and lower the common interpolation variable on every intercomponent edge from one to zero. The endpoint term stops, and each integrated derivative selects a joining edge. Freeze all newly internal pairs at that joining value and repeat on the other pairs, starting at the last value reached. This is iterated one-variable integration of the exponential, with the derivative factors already extracted. Ordered joining values partition the edge cube of each forest, giving the minima above and zero between final components. The forest sum factors over its components. The exponential formula for labeled objects with the $1/m!$ factor therefore selects trees in the logarithm. At each threshold the weighted energy including self terms is the ordinary sum restricted to components, averaged over thresholds. Stability bounds the exponential by $e^{Cn}$, $n=\sum_i l_i$. This works before path closure as well.

### Free integration and removal of the volume

One may impose closure on each lifted path by a smooth nonnegative periodic approximate identity $\rho_\delta(X_l-x)$ of mass one per cell and support within distance $\delta<1/4$ of the period lattice, integrating the start $x$ over a torus cell. Unit-time heat kernels are bounded uniformly by the short-time uniformly elliptic Gaussian estimate summed over periods, and the same holds from time $1/2$ onwards by conservation. For a marked time $s\in[0,l]$ the free path measure with start integrated has bounded one-time density, also for approximate closure. Indeed integrate
$$
 p_s(x,y)p_{l-s}(y,z)\rho_\delta(z-x)\,dx\,dz .
$$
Bound the longer kernel uniformly and integrate the other by symmetry and conservation after integrating the mollifier. This includes the endpoint cases. For a leaf with a fixed parent, each of the $l k$ strand pairs imposes a unit ball at a specified fractional time. Integrating that leaf costs at most $C l k$. Root integration costs $C L^3$. Entirely analogous bounds hold with exact closure. The unsigned trace before the logarithm is finite at small activity since even dropping the interactions after the stability estimate bounds its series by $\exp(C L^3\sum_l(Cz_*)^l/l)$.

The sum over tree degrees is $(\prod_i l_i)n^{m-2}$ by the Prüfer sequence. Cancel the cycle denominators, bound the number of ordered length compositions by $2^n$ and use $\sum_m n^m/m!\le e^n$. The absolute log coefficient per volume at length $n$ is bounded by $(Cz_*)^n$ including the one-cycle case. Applying the identities first formally in a scalar multiplying all activities and then exponentiating the convergent connected series gives the genuine trace. The log is chosen from zero activity and agrees with the real log for real physical sources by positivity.

### Differentiating the inhomogeneous diffusion

We give the closure estimate explicitly since differentiating a diffusion bridge as though its path law were independent of the kinetic matrix would leave a gap. Work first at fixed $n,L,\delta$ on ordinary independent Brownian paths. Differentiate up to **three** times in total. Write $J_t=\partial X_t/\partial x$ and use $D$ in this subsection for the Brownian derivative. For a single path ending at $l$ let $H_s=1_{l-1\le s\le l}\sigma(X_s)^{-1}J_s$. Then
$$
D_s X_l=J_lJ_s^{-1}\sigma(X_s),\qquad
\int D_sX_l H_s\,ds=J_l .
$$
The first formula follows by the linearized stochastic equation started at $s$. For any scalar weight $G$ and endpoint test $f$ transfer a coordinate derivative by
$$
\mathbb E[(\partial_j f)(X_l)G]=
\mathbb E\left[f(X_l)\sum_b\left(
G(J_l^{-1})_{bj}\int H_{\cdot b}\cdot dB
-\int D_s[G(J_l^{-1})_{bj}]\cdot H_{sb}\,ds
\right)\right].
$$
Here $H_{sb}$ means column $b$ at time $s$. This follows by applying adapted Itô duality to $f(X_l)G(J_l^{-1})_{bj}$ and the column of $H$. The duality itself follows from Gaussian integration by parts first for adapted step functions, then by square-integrable approximation. No differentiation of the closure kernel remains after at most three transfers. Other paths may be held fixed.

We specify the bounds permitting these operations. At any fixed finite order and finite $p\ge2$, the $L^p$ norms of the flow derivatives, inverse Jacobian, parameter derivatives, magnetic line integral and their Brownian derivatives in the corresponding time $L^2$ tensor norms are bounded by $C_p e^{C_p l}$, uniformly in the start and the size. Use $X-x$ for the undifferentiated displacement. Indeed the first variation has linear drift and noise with bounded coefficients. The inverse solves the inverse matrix Itô equation (noise multipliers $-D\sigma_j$ on the right and drift multiplier $\sum_j(D\sigma_j)^2-D(\operatorname{div}M/2)$). Higher variations have the same linear highest-order part with forcing a finite sum of products of lower variations times bounded derivatives. For Brownian derivatives include the initial term at the insertion time. On each unit interval the martingale maximal inequality and Gronwall bound the $p$-th moment of the supremum by a fixed multiple of the initial moment plus the integrated forcing moments. Induction with Hölder at higher finite exponents and iteration over intervals gives the stated exponential bound. Integrating insertion times costs only powers of $l$. This argument also applies to the Itô form of the magnetic integral and the adapted integrals above by differentiating their integrands and including the insertion terms. Smooth variation follows by the same linear estimates on difference quotients. The complex phase itself has modulus one.

For clarity, the exponential moment bound here is growth **in length** of polynomial moments. The following weighted closure argument avoids taking any supremum of the approximate delta. For a single-path weight $W\ge0$ formed from a fixed polynomial in squared variation norms or contractions as above, at any fixed time arguments,
$$
 \sup_{x,\delta}\mathbb E[W\,\rho_\delta(X_l-x)]\le C e^{Cl}.
$$
Partition the lifted displacement by a smooth bounded-overlap unit lattice partition $\chi_k$, and choose a slightly larger cutoff $\psi_k=1$ on each support. The triple primitive (one integral in each coordinate from minus infinity) of $\chi_k\rho_\delta$ has supremum at most a constant by its mass on the tile. Transfer its three derivatives with weight $W\psi_k(X_l-x)$ by the displayed formula. Every resulting term retains a cutoff or its derivative, hence is supported at displacement within bounded distance of $k$. Cauchy–Schwarz, the variation estimates and the twelfth displacement moment bound each tile by $C e^{Cl}(1+|k|)^{-6}$. Sum over $k\in\mathbb Z^3$. One may use bounded smooth primitives by truncation at infinity. For weights involving norms use even powers of Hilbert norms so that all transferred derivatives exist. The same proof applies with any fixed polynomial power of the weight.

Finally expand the at most three source differentiations and closure transfers by the product rule. Scalar and interaction exponentials keep their original absolute majorants. Differentiating an edge retains the same range indicator for that strand pair since all spatial derivatives have that support. Differentiated exponents introduce at most $C n^2$ choices per hit and their extra range indicators may be dropped. Only a bounded number of paths per term carry variation factors. For fixed integration times these are bounded by products of one-path polynomial weights using Cauchy–Schwarz for time contractions. Bound the product by a sum of fixed powers on single paths by the arithmetic-geometric mean inequality. Take that weighted path as tree root, integrate ordinary leaves first, then apply weighted closure. All term counts beyond the original tree sum cost only a fixed polynomial in $n$. Thus through order three the per-volume bound is $C(1+n)^k(C' z_*)^n$ uniformly in $L,\delta$, for fixed $k,C,C'$. Reduce $z_0$ accordingly.

For fixed lengths approximate closure converges to exact closure. One justification is the same primitive argument with a smooth bounded path weight and its bounded-moment variations. The weighted endpoint density on a tile is obtained by transferring the three derivatives onto the weight and integrating against a product of half-line indicators, continuous in their endpoints by the ordinary endpoint density and dominated convergence. Apply successively to the finitely many independent paths, with summable tile tails. Equivalently for the heat trace these are continuous kernels from the sector heat equation. The series bound now gives pointwise convergence of the mollified log series. The uniform third derivative bound gives compactness through order two on any smaller closed source box, so the true $g_L$ inherits the uniform $C^2$ estimate.

### Passing to macroscopic coordinates

At fixed lengths restrict all excursions to a large bounded radius using continuous cutoffs. On the complement mark an exceptional loop as root and integrate the remaining leaves. The mass per starting point of this exception tends uniformly to zero with the radius. Split a closed bridge at its midpoint, bound the return kernel on one half and use time reversal on the other, with the ordinary diffusion maximal estimate on the lift. A path with large winding also needs at least one such large half-excursion. On the restricted set choose one starting point $Ly$. Lift neighboring starts along the tree, so all relative starts lie in a fixed bounded region for sufficiently large $L$. Taylor's formula freezes the one-body data there and replaces each stress difference by $\nabla b(y)r$ for the short displacement $r$. Positive-time kernels converge locally by parabolic interior compactness, with the unique limit identified by diffusion convergence on the lift. The bridge and magnetic-integral argument in the main text then applies jointly to the finitely many paths. Integrate the bounded relative starts and $y$, remove the cutoffs, and finally sum over lengths. This proves the indicated spatial integral with exactly the homogeneous cycle coefficients. Only local coefficient convergence, ellipticity and bounded first few derivatives enter this limit. The frozen linear change of variables in the main text supplies the limiting tilt derivatives also for the stated finite-regularity data.

For background on the linearized stochastic equation and Brownian derivative see [Hairer, stochastic analysis notes, section 6.2](https://www.hairer.org/notes/StochasticAnalysisCourse.pdf). The tree bound with the stress term and the uniform closure estimates above are given for the present model.
