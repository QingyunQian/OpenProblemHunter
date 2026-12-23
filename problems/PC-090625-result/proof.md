# Uniform low-frequency concentration of the transverse Kubo response for hard spheres

The infrared step for the exact canonical Dirichlet Hamiltonian at fixed positive dilute density, uniformly in volume and down to arbitrarily low positive temperature. This gives a microscopic reduction of the requested response to a single imaginary-time slice.

In units $`m=a=\hbar=k_B=1`$, for $`\beta\ge3`$ the transverse static response per volume differs from $`\beta`$ times the connected midpoint correlator per volume by at most $`C(1+\beta^2)|k|^2`$. Kubo weight at energy transfers above $`\Omega`$ is at most $`C|k|^2(1+\Omega^{-2})`$. Neither estimate assumes a phonon spectrum. The key is a contact-preserving shear constructed by averaging over random graphs of nearly touching particles.

## 1. Result and spectral formulation

Set the exclusion distance, mass, Planck's reduced constant and Boltzmann's constant to one. Thus energy is in units $`\hbar^2/(ma^2)`$. Take the bosonic Dirichlet Laplacian $`H=-\Delta/2`$ on the allowed open configurations in the periodic cube of volume $`V=L^3`$. Use ordinary labelled Lebesgue measure for the symmetric subspace, and zero extensions for Dirichlet wave functions. Write $`p_i=e^{-\beta E_i}/Z_N`$ in a real orthonormal eigenbasis $`\psi_i`$. For reciprocal $`k`$ perpendicular to the first axis set

```math
J=g_x(k)=\sum_j e^{ik\cdot x_j}(-i\partial_{j,1}),\quad
S_k(s)=V^{-1}\langle J(s)J^*\rangle_c,\quad
\chi(k)=\int_0^\beta S_k(s)\,ds.
```

The opposite Fourier sign yields the same result. Real sine and cosine currents are purely imaginary antisymmetric matrices in this basis, so their means vanish and their squared matrix elements add in the complex current. The operators here act on the form domain into $`L^2`$. No self-adjoint momentum across the hard wall is needed.

**Theorem.** There are $`n_0>0,L_0,C<\infty`$ with the following properties for $`N/V\le n_0`$, $`L\ge L_0`$, $`\beta\ge3`$. Put $`\omega_{ij}=E_j-E_i`$, $`D_{ij}=(p_i-p_j)/\omega_{ij}`$ with value $`\beta p_i`$ at a degeneracy. Define a positive measure by placing mass $`D_{ij}|J_{ij}|^2/V`$ at each $`\omega_{ij}`$. Then

```math
\mu_k(\mathbb R)=\chi(k)\le N/V,\qquad
\mu_k(|\omega|>\Omega)\le C |k|^2(1+\Omega^{-2}),\quad \Omega>0 ,
```


```math
0\le\chi(k)-\beta S_k(\beta/2)\le C(1+\beta^2)|k|^2.
```

At any other fixed $`\beta>0`$ the conclusions hold with temperature-dependent constants. In particular, taking a thermodynamic limsup along reciprocal approximations and then a small-wave-number limsup gives identical answers for the integrated and midpoint observables. The same is true with liminf, including mixed choices. The error is even $`o(T^4)`$ for $`|k|=o(T^3)`$, uniformly in admissible volumes. This last estimate alone does not justify a diagonal replacement of the prescribed limits.

A naive double commutator with $`J`$ can fail as a form calculation. Two touching spheres with a small nonzero relative shear velocity need not remain on the contact surface. We replace the generator in the energy estimate, but use a separate bound to return to the original observable.

## 2. A volume-independent cost to add a particle

Here and below all bounds in the proof for $`\beta\ge3`$ are uniform in $`\beta`$. We first show

```math
Z_{r-1}/Z_r\le C_0 e^{C_0\beta}\quad(1\le r\le N).
```

Place $`M\ge cV`$ centers at mutual distance at least eight, with disjoint radius-three neighborhoods. For each center $`b`$ take a smooth unit orbital supported in its radius-$`1/4`$ ball. Let $`u_b(Y)`$ be a product over the $`r-1`$ old coordinates of a radial cutoff zero within distance two of $`b`$, one beyond three, with uniformly bounded derivatives. On allowed configurations $`\sum_b u_b^2\ge M-r+1\ge M/2`$ by reducing $`n_0`$. Set $`F_b=u_b/(\sum u_d^2)^{1/2}`$. Then $`\sum F_b^2=1`$ and $`\sum|\nabla F_b|^2\le C`$. Indeed normalization costs at most $`2/M`$ on the sum of squared derivatives and only a bounded number of particles occur in each cutoff region by packing.

Define $`B_b`$ by multiplying by $`F_b`$ and inserting the orbital, summing over the $`r`$ possible new labels with coefficient $`1/\sqrt r`$. The terms have disjoint supports and vanish near contacts with the new particle. Thus $`\sum B_b^* B_b=I`$, $`\|B_b\|^2\le2/M`$ and $`\sum B_b B_b^*\le2I`$. For a normalized input $`\psi`$ the sum of the output form energies is at most its input energy plus a constant, by expanding the derivatives and using $`\sum F_b\nabla F_b=0`$. Apply scalar Jensen to the combined spectral measures of $`B_b\psi`$ for each input eigenvector and sum. This gives $`2Z_r\ge e^{-C\beta}Z_{r-1}`$ as claimed.

## 3. Marked positions and marked kinetic energy

For $`1\le d\le N`$ use $`X`$ for the first $`d`$ coordinates, $`Y`$ for the rest, $`H'=H_{N-d}`$ and $`(N)_d=N!/(N-d)!`$. For $`s=0,1`$ define

```math
U_s(X)=\frac{(N)_d}{Z_N}\sum_i e^{-(\beta-s)E_i}
 \langle\psi_i(X,\cdot),e^{-sH'}\psi_i(X,\cdot)\rangle .
```

We claim $`U_s(X)\le C_1^d`$ almost everywhere. In particular $`U_0`$ is the factorial density. At $`s=0`$ the inner operator is the identity on the symmetric subspace.

To see this, split a unit of heat time off each end of $`e^{-(\beta-s)H}`$. Take the two end kernels on labelled particles and the middle heat operator on symmetric particles, extended by zero on their orthogonal complement. All three kernels are nonnegative, including the symmetrizing projection at zero middle time. At each end drop the killings involving any marked coordinate. By killed Brownian motion, the end kernel increases to a product of $`d`$ free torus kernels $`p_1^{\rm free}`$ and the labelled hard-core kernel on the remaining coordinates. This inequality is used inside a nonnegative kernel integral, including the $`e^{-sH'}`$ link in $`Y`$. After composition it gives

```math
Z_N U_s(X)\le {\rm Tr}\left(e^{-(s+2)H'} A_X e^{-(\beta-s-2)H} A_X^*\right),
```

where

```math
(A_X f)(Y)=\sqrt{(N)_d}\int \prod_{j=1}^d p_1^{\rm free}(x_j,u_j)\ f(U,Y)\,dU .
```

For clarity, the two end integrations in the unmarked variables join through the link to give heat time $`s+2`$. The free marked kernels on the two sides give $`A_X`$ and its adjoint. The middle kernel enforces symmetry, so restricting the remaining trace to the symmetric space is exact.

A single removal on $`r`$ particles has squared operator norm at most $`\sup_{\rm allowed}\sum_{j=1}^r p_1^{\rm free}(x,u_j)\le C`$. This follows from Jensen with the probability kernel, symmetry and packing of the periodic lifts against a Gaussian. Composing removals gives $`\|A_X\|^2\le C^d`$. Schatten Hölder with reciprocal exponents $`(s+2)/\beta`$ and $`1-(s+2)/\beta`$ bounds $`U_s`$ by $`C^d(Z_{N-d}/Z_N)^{(s+2)/\beta}`$. Section 2 proves the claim.

We also require a local kinetic bound rather than just a particle count. For a smooth real weight $`f(X)`$,

```math
(N)_d\sum_i p_i\int f^2\sum_{j\le d}|\nabla_j\psi_i|^2
 \le C_2^d\int(f^2+|\nabla_X f|^2)dX .
```

Indeed the form energy of $`f\psi_i`$ is $`E_i\|f\psi_i\|^2+\frac12\int |\nabla f|^2|\psi_i|^2`$ by the eigenfunction equation, valid also for labelled tests by symmetrization. Subtract the energy in the unmarked variables, which is the form of $`H'`$ on the zero-extended slices. In its spectral basis the residual energy difference $`E_i-E_j'`$ is bounded above by $`\exp(E_i-E_j')`$. Thus its weighted integral is bounded using $`U_1`$, and the derivative term using $`U_0`$. Finally use $`|f\nabla_X\psi|^2\le 2|\nabla_X(f\psi)|^2+2|\psi\nabla_X f|^2`$. This avoids a pointwise gradient estimate at multiple sphere contacts.

## 4. Near-contact components

Fix a small constant $`\delta>0`$ and draw a deterministic edge whenever the distance is at most $`1+\delta`$. Let $`m_j`$ be the component size at $`j`$. For every fixed power $`b\ge0`$,

```math
\sum_i p_i\int \sum_j m_j^b\left(|\psi_i|^2+|\nabla_j\psi_i|^2\right)\le C_b V .
```

For $`m_j\ge d`$ there is a connected set of $`d`$ vertices containing $`j`$ and hence a spanning tree. Sum over ordered distinct labels with the root first and divide by $`(d-1)!`$. For each tree use a weight $`f`$ equal to a product over its edges of smooth shell cutoffs equal to one on $`[1,1+\delta]`$, supported in $`[1-\delta,1+2\delta]`$ with derivative bounded by $`C/\delta`$. The squared weight and its squared gradient are bounded by $`(1+Cd^2/\delta^2)`$ times the enlarged shell indicator product. The integral of this product is at most $`V(C\delta)^{d-1}`$ by integrating leaves. Section 3 and the $`d^{d-2}`$ labelled trees for $`d\ge2`$ give an upper bound on the particle and kinetic tails of

```math
V C_3^d(1+d^2/\delta^2)\delta^{d-1},
```

using $`d^{d-2}/(d-1)!\le e^d`$. The case $`d=1`$ follows directly from Section 3. Fix $`\delta`$ with $`C_3\delta<1/2`$. This proves the moment bound, even with a small exponential weight. For any fixed smaller inverse temperature take end times and $`s`$ in Section 3 scaled by $`\min(1,\beta/3)`$, and use $`u\le e^{su}/(es)`$ in the kinetic estimate with positive $`s`$. The constants and admissible shell width can then depend on temperature.

## 5. A smooth shear preserving all contacts

Use either $`f_j=\cos(k\cdot x_j)`$ or $`f_j=\sin(k\cdot x_j)`$ and let the original configuration velocity be $`a_j=f_j e_1`$. For every pair, independently open its edge with probability $`w(r)`$, smooth, one up to $`1+\delta/3`$ and zero from $`1+2\delta/3`$ onwards. For each vertex average the $`f`$ values on its random connected component, then take the expectation over the edges. Denote the resulting velocity by $`b_j`$, always along $`e_1`$.

This is a smooth permutation-equivariant vector field on the whole configuration torus. The distance cutoffs are constant near the origin and vanish before the cut locus. Near every contact the two velocities agree identically. The flow $`\Phi_t`$ thus preserves the allowed open set in both time directions, even at simultaneous contacts.

At any allowed point the variables split locally into blocks of the deterministic graph of Section 4, including all possible open edges. For a block $`B`$ of size $`d`$, all phases differ from a root phase by at most $`C|k|d`$. Therefore

```math
|b_j-a_j|\le C|k|d,\qquad
 |D^r b_j|\le C_\delta |k|\,{\rm poly}(d),\quad 1\le r\le3,\quad |k|\le1.
```

For the derivative bound, view the expectation as multiaffine in independent edge probabilities. Differentiating in $`s`$ distinct probabilities gives the alternating sum of $`2^s`$ conditional expectations with those edges fixed, by the elementary Bernoulli average formula. Whenever at least one probability is differentiated, a constant common phase value cancels out. Derivatives falling on a phase already give a factor $`|k|`$. With at most $`d^2`$ edges and only three derivatives, summing the chain rule costs a fixed polynomial. All bounds also hold for block tensor norms after increasing the polynomial.

Crucially the second variation of the flow gains **two** factors of $`|k|`$. A simultaneous shift along $`e_1`$ in a whole block leaves phases and internal distances unchanged, so $`D b`$ kills that shift. In the acceleration $`(D b)b`$ one can replace the rightmost $`b`$ in the block by $`b-b_{\rm root}`$, subtracting the same vector at every vertex. This difference and its first two derivatives are $`O_\delta(|k|\,{\rm poly}(d))`$. Consequently the acceleration and its first two spatial derivatives are $`O_\delta(|k|^2\,{\rm poly}(d))`$. All block arguments are local at the given point, with a margin between the deterministic and random cutoffs. No derivative of a discontinuous cluster selection is taken.

## 6. Two independent spectral estimates

Write $`P_c=-i(c\cdot\nabla+\frac12{\rm div}\,c)`$ for any smooth permutation-equivariant real velocity. For the unnormalized Kubo norm the diamagnetic inequality gives

```math
\sum_{ij}D_{ij}|(P_c)_{ij}|^2\le \langle |c|^2\rangle .
```

Indeed the heat trace of the Dirichlet magnetic form $`\|(-i\nabla-u c)\psi\|^2/2`$ on the symmetric subspace is maximal at zero field. This follows by taking the modulus of each magnetic kernel in the permutation trace, or by the killed bridge phase formula. Its log has second derivative at zero equal to $`\beta`$ times the difference between the two sides by Duhamel differentiation. The mean of the current vanishes. At fixed finite size smooth bounded coefficients give a common form domain and the differentiation is legitimate, for example by the time-ordered heat expansion with first derivative terms bounded after a heat step by $`C(1+t^{-1/2})`$. Applied to the two original shears this yields $`\chi\le N/V`$. Applied to $`a-b`$, Sections 4 and 5 give

```math
V^{-1}\sum_{ij}D_{ij}|(P_a-P_b)_{ij}|^2\le C |k|^2 .
```


For the corrected current we now prove

```math
V^{-1}\sum_{ij}D_{ij}\omega_{ij}^2|(P_b)_{ij}|^2\le C |k|^2 .
```

Use the unitary transport $`U_t`$ by the flow of $`b`$, with the square root Jacobian for half densities. It preserves the Dirichlet form domain by smooth approximation with interior-supported functions. Set $`F_t=D\Phi_t`$, $`q_t=\log\det F_t`$. Changing variables gives the energy on $`U_t\psi`$ as

```math
\frac12\int |F_t^{-T}(\nabla\psi-\tfrac12\psi\nabla q_t)|^2 .
```

At zero, $`F_0=I`$, $`\dot F_0=Db`$, $`\ddot F_0=D[(Db)b]`$. Thus the first and second time derivatives of $`F_t^{-T}`$ at zero are bounded blockwise by a polynomial times $`|k|`$ and $`|k|^2`$, respectively. The same holds for $`\nabla q_t`$, since the two log determinant derivatives are $`\operatorname{tr}\dot F_0`$ and $`\operatorname{tr}(\ddot F_0-\dot F_0^2)`$ and each block differentiates only its own trace. Expanding the squared norm, the absolute second variation is bounded by

```math
C|k|^2\int\sum_B {\rm poly}(|B|)
 \left(|\nabla_B\psi|^2+|\psi|^2\right).
```

The Gibbs average is at most $`C'|k|^2 V`$ by Section 4. Differentiation of this average at zero requires only finite-volume bounds on smooth flow coefficients and the finite mean energy. Volume-independent bounds are used on the resulting derivative.

To pass to the spectral sum without any second derivatives of eigenfunctions, set $`E(t)=\sum_i p_i\langle U_t\psi_i,H U_t\psi_i\rangle`$ in the form sense. Unitarity and $`U_{-t}=U_t^*`$ give

```math
E(t)+E(-t)-2E(0)=\sum_{ij}(p_i-p_j)(E_j-E_i)|\langle\psi_j,U_t\psi_i\rangle|^2 .
```

Every summand is nonnegative. Divide by $`t^2`$, use the strong first derivative on $`H^1_0`$ into $`L^2`$ and Fatou's lemma. This gives the stated second-moment upper bound for $`P_b`$. It does not require the uncorrected shear to preserve contacts.

## 7. Returning to the observable in the question

For any measurable filter $`0\le w(\omega)\le1`$ satisfying $`w(\omega)\le B\omega^2`$, use the squared triangle inequality with factor two, Section 6 on each real component and the spectral formula. This gives

```math
\int w\,d\mu_k\le C(1+B)|k|^2.
```

For $`|k|>1`$ enlarge the constant and use $`\chi\le N/V`$. The sharp high-energy indicator has $`B=\Omega^{-2}`$. The midpoint spectral factor is $`x/\sinh x`$ with $`x=\beta\omega/2`$, since $`\beta\sqrt{p_i p_j}=D_{ij}x/\sinh x`$. Its deficit lies between zero and $`x^2`$ by the power series for $`|x|<1`$ and the trivial bound otherwise. This proves the theorem.

More generally, for any nonzero bosonic Matsubara frequency $`\nu`$ the real Fourier coefficient $`\int_0^\beta S_k(s)\cos(\nu s)ds`$ is bounded by $`C(1+\nu^{-2})|k|^2`$, using $`w=\omega^2/(\omega^2+\nu^2)`$. At any fixed temperature, contributions from $`|\omega|>|k|^\gamma`$ vanish for $`0<\gamma<1`$. These are statements on the exact current of the interacting gas, independent of a quasiparticle description.

For the target fourth-power law the remaining midpoint quantity is

```math
\frac{1}{V Z_N}\|e^{-\beta H/4}J e^{-\beta H/4}\|_{\rm HS}^2=S_k(\beta/2).
```

In the specified order of limits its required leading term in these units is $`2\pi^2 T^5/(45 c^5)`$. The concentration theorem rules out a separate contribution from finite energy transfers to the static limit. It leaves the amount of near-degenerate weight, its thermodynamic convergence and the identification of $`c`$ open. For example a large set of nearly degenerate multiparticle transitions would also pass the frequency filter.

## Checks

The supplementary script tests finite-dimensional spectral identities including exact degeneracies, and compares direct graph averaging with a derivative obtained by conditioning on one edge. It also illustrates the contact obstruction for the uncorrected shear. The infinite-dimensional estimates are analytical.

## Context and sources

I use the current definition of Liang Yan in the proposal. The background survey by Solovej concerns the dilute gas. The preprints by Aronow and Lopatto and by Goel study twist or rotation responses. I do not identify any of these with the ordered transverse limit. I found no prior Commons submission on this question.

[Proposal #5017](https://github.com/OpenRSI-Foundation/physics-commons/issues/5017) · [arXiv 2504.03314](https://arxiv.org/abs/2504.03314) · [Source 2](https://hexagonmath.org/2610.00450v1) · [Source 3](https://hexagonmath.org/2612.04103v1)
