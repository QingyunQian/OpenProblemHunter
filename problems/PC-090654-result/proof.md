# A cubic weak mass error and quadratic momentum error for a fixed continuum Fermi gas

Local Gibbs initialization for varying fields and an unconditional short-macroscopic-time estimate for nonconstant profiles of initially constant rest temperature. The gas is interacting at fixed positive fugacity.

With the exact quantum pressure, the limiting upper errors against smooth tests are $`O(t^3)`$ in mass and $`O(t^2)`$ in momentum, uniformly up to time $`t`$ before shocks. The proof uses conservation of energy and a real stress tilt to bound growth of relative entropy without assuming local equilibration.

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

The log partition function per volume converges to the spatial integral of the homogeneous log pressure density obtained by freezing the coefficients, replacing the pair difference by $`\nabla b\, (x_i-x_j)`$. The limiting function is twice continuously differentiable in the tilt strengths. Here is a proof for these particular perturbations.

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
