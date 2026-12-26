# A bounded local witness to heat in an interacting continuum gas

I take the one-dimensional fermion test case of the question. The high momentum tail presents two distinct problems. One needs bounds for the **interacting canonical** initial state, and one needs to test heat with an observable to which trace-norm estimates apply. The solution below localizes the contact in a commutator and increases the momentum cutoff in the energy measurement with distance. The localization cost of the contact is independent of that cutoff.

## 1. Result and hypotheses

Set $`\hbar=k_B=1`$. Use a periodic box of integer length $`L`$ and the spinless fermion Hamiltonian

```math
H_N=\sum_{i=1}^N-\partial_i^2+\sum_{i<j} v(x_i-x_j).
```

Here $`v`$ is the periodization of a fixed real, even, nonnegative $`C^\infty`$ function of range $`r_0<\infty`$. This includes nonzero smooth repulsions of arbitrary fixed strength. Take any fixed $`0<\beta_c<\infty`$, $`N/L`$ bounded by a fixed density, and $`L\ge16(r_0+3)`$. The cold state is $`e^{-\beta_c H_N}/Z_N`$. On full Fock space use $`H=\oplus_N H_N`$.

Take a bounded contact of the form

```math
V(t)=\sum_\alpha D_\alpha(t)\otimes B_\alpha
```

where the finite list of $`B_\alpha`$ consists of number-preserving polynomials in creation and annihilation operators smeared against smooth functions in a fixed interval. Norms of $`D_\alpha(t)`$ on the other degrees of freedom are bounded by a fixed constant. The contact is self-adjoint, with bounded measurable switching, and vanishes at both ends. Pieces can be split into unit neighborhoods with a fixed smooth partition. This includes local changes in the energy of a wave packet and hopping between local orbitals coupled to an engine observable. The cold gas remains a continuum with unbounded kinetic energy and infinitely many modes even in the contact interval. No ultraviolet truncation of its dynamics is made. The drive and hot side may be arbitrary provided the decoupled evolution exists, with the usual finite heats and entropies. Use the initially uncorrelated preparation of the [engine problem](https://arxiv.org/abs/1701.01914).

**Bound.** There are constants $`C_0,C_1,C_2>0`$ depending on the fixed gas parameters, contact, and length units, independent of $`N,L`$ and of the hot-side or engine protocol within those bounds. For any sufficiently large integer $`R`$, with a fixed minimum $`R_0`$ independent of volume,

```math
\boxed{\displaystyle
  \eta_C-\eta\ \ge\
  \frac{T_c}{2 Q_h}
  \frac{[Q_c-C_1(1+\tau)e^{C_2\tau} R^{-2}]_+^2}
       {C_0^2 R^4}.}\tag{1}
```

One may choose $`R=\max(R_0,\lceil\sqrt{2C_1(1+\tau)e^{C_2\tau}/Q_c}\rceil)`$, even if this covers the entire box. This gives a strictly positive bound for fixed positive heats. The constants below are estimates, with no attempt to optimize the time dependence. The result concerns the specified interacting gas and smooth contacts. It makes no assumption of a maximum particle speed and no assertion for singular point contacts, higher dimensions or arbitrary Bose reservoirs.

## 2. Thermal input without a free-gas assumption

Write $`\beta=\beta_c`$, $`\langle\cdot\rangle_n`$ for the $`n`$-particle Gibbs state, $`T_n`$ for its kinetic operator and $`a_p`$ for annihilation in $`f_p(x)=L^{-1/2}e^{ipx}`$, $`p\in (2\pi/L)\mathbb Z`$. I first prove, for each integer $`s\ge2`$,

```math
M_s=\sum_p |p|^{2s}\langle a_p^*a_p\rangle_N\le C_s L. \tag{2}
```


**Local exclusion estimate.** On an interval of fixed length the form $`\|\partial^s u\|^2`$ on $`H^s`$ has eigenvalues bounded below by $`c_s j^{2s}-C_s`$ in increasing order. To see this, impose matching endpoint derivatives through order $`s-1`$, a restriction of codimension at most $`s`$, use the periodic Fourier eigenvalues and apply min-max interlacing. Antisymmetry therefore gives on a sector with $`n`$ particles in the interval

```math
\sum_{i=1}^n\|\partial_i^s u\|^2
 \ \ge\ (c'_s n^{2s+1}-C'_s n)\|u\|^2. \tag{3}
```

This includes $`s=1`$. Restricting to the interval requires no boundary values. One can fix all outside coordinates, apply (3), then integrate and sum over which labels are inside.

**One more particle.** The partition ratio $`Z_{N-1}/Z_N`$ is bounded above uniformly. Here are details to keep fixed particle number. For $`n=N-1`$,

```math
\langle T_n\rangle_n\le \langle H_n\rangle_n
 \le (2/\beta)\,[\log Z_n(\beta/2)-\log Z_n(\beta)]\le CL .
```

The last upper estimate uses the free grand partition sum at fugacity one for the first logarithm by nonnegativity of $`v`$. For a lower bound on the second logarithm use Jensen in a Slater determinant of the $`n`$ lowest plane waves. Its kinetic energy is $`O(L)`$ and the pair density is at most $`(n/L)^2`$. For $`U_x=\sum_{i=1}^n v(x-x_i)`$, (3) with $`s=1`$ on fixed overlapping intervals covering the interaction neighborhoods now yields

```math
\int \langle U_x^2\rangle_n\,dx\le CL.
```

Indeed the integral is bounded by a constant times the sum of squared particle counts on the enlarged intervals, which have bounded overlap.

Choose $`M`$ plane waves in a bounded momentum band with $`M\asymp L`$, $`M\ge 2N`$ (enlarge the band using the density bound). Write $`P`$ for this list. For an orthonormal eigenbasis $`\psi_b`$ in sector $`n`$, of energies $`E_b`$, the vectors $`a_p^*\psi_b`$ with $`p\in P`$ have sum of outer products at most $`N I`$ on sector $`N`$. For each $`b`$ their total squared norm over $`p`$ is at least $`M-n`$. The Gibbs-weighted sum of energy increments

```math
S=\sum_{p\in P}\langle a_p[H,a_p^*]\rangle_n
```

is at most $`CL`$. The kinetic part is bounded by $`\sum_{p\in P} p^2`$. For the interaction part use $`[H-T,a_p^*]=\int f_p(x)a_x^* U_x\,dx`$, with $`a_x`$ the field distribution. Anticommuting $`a_p`$ through $`a_x^*`$ gives a direct term $`(M/L)n\int v`$. For the other term $`\|\sum_{p\in P} f_p(x)a_p\|=\sqrt{M/L}`$ by the canonical anticommutation relations (CAR). Cauchy–Schwarz in the particles, Gibbs weights and $`x`$ bounds it in absolute value by

```math
\sqrt{M/L}\sqrt n\,\left(\int\langle U_x^2\rangle_n dx\right)^{1/2}.
```

These are form identities on smooth fixed-particle vectors. In particular $`\int\|a_x\psi_b\|^2 dx=n`$.

Let $`D=\sum_{p\in P}\langle a_pa_p^*\rangle_n\ge M-n`$. Apply Jensen first to $`e^{-\beta H_N}`$ on each normalized nonzero insertion vector, extracting $`e^{-\beta E_b}`$, and then to the increments with their Gibbs times squared-norm weights. This gives

```math
NZ_N\ \ge\ Z_n D\exp(-\beta S/D),
```

as needed.

**Removal tail.** On sector $`N`$, write

```math
[H,a_p]=-p^2 a_p-R_p,\qquad
 R_p=\int \overline{f_p(x)}\, U_x a_x\,dx ,
```

where $`U_x`$ now acts after removal. In $`\langle a_p^*a_p\rangle_N`$ resolve the initial and final energy eigenstates $`b,d`$ in sectors $`N,N-1`$. If $`E_b-E_d\ge p^2/2`$, use $`e^{-\beta E_b}\le e^{-\beta p^2/2}e^{-\beta E_d}`$ and $`\|a_p^*\|\le1`$. On the complement, $`|p^2+E_d-E_b|>p^2/2`$. Hence for $`p\ne0`$,

```math
\langle a_p^*a_p\rangle_N\le (Z_{N-1}/Z_N)e^{-\beta p^2/2}
            +4|p|^{-4}\langle R_p^*R_p\rangle_N . \tag{4}
```

By Parseval and the product rule, for a normalized smooth vector $`\psi`$,

```math
\sum_p |p|^{2s-4}\|R_p\psi\|^2
 \le C_s\sum_{j}\sum_{\ell=0}^{s-2}
 \int n_j^2\sum_{i:x_i\in I_j}|\partial_i^\ell\psi|^2 .
```

Here $`I_j`$ are fixed-length intervals of bounded overlap, each containing a unit cell and its range-$`r_0`$ neighborhood, and $`n_j`$ counts particles in $`I_j`$. Use $`|p|^0=1`$ when $`s=2`$. In position space $`a_x\psi`$ is $`\sqrt N`$ times the wave function with one coordinate fixed at $`x`$. Every derivative of $`U_x`$ in this calculation is bounded by a constant times the local count.

For each interval restrict to a sector with $`n_j=n>0`$. The one-dimensional interpolation inequality

```math
\|\partial^\ell u\|^2\le C_s(h^{2(s-\ell)}\|\partial^s u\|^2+h^{-2\ell}\|u\|^2),\qquad 0<h\le1,
```

follows by bounded extension from the fixed interval and Fourier splitting, or by rescaling the unit-interval inequality on pieces of length comparable to $`h`$. Choose $`h=\delta n^{-1/(s-\ell)}`$. After multiplication by $`n^2`$ and summation over the $`n`$ coordinates, the high derivative has arbitrarily small coefficient, and the remaining power of $`n`$ is $`1+2s/(s-\ell)\le 1+s`$. By (3) this lower power can itself be absorbed with arbitrarily small coefficient and a constant per interval. Bounded overlap then gives

```math
\sum_p |p|^{2s-4}\|R_p\psi\|^2
 \le \epsilon\sum_i\|\partial_i^s\psi\|^2+C_{s,\epsilon}L .
```

Average and insert in (4). Choosing $`4\epsilon<1`$ proves (2). All absorptions are legitimate before taking uniform bounds. At fixed $`N,L`$ the smooth bounded potential on the compact configuration torus gives finite Sobolev moments of the heat operator by elliptic regularity and exponential spectral decay.

## 3. Weighted propagation with the contact switched on

I use the momentum-adapted forms and two specific estimates of [Lemm, Lu and Singh, Definitions 2.1–2.4, Propositions 2.6 and 2.8](https://arxiv.org/pdf/2611.11655). Here is the input and how its hypotheses are met. The time evolution in these propositions is that of the **isolated** gas. In particular I do not assume a propagation bound for the driven joint state.

Let $`\sum_j\chi_j^2=1`$ be their smooth translated partition, with integer cell labels, $`\chi_j`$ supported within distance one of $`j`$. Use periodic Fourier modes $`e_{jk}`$ on the enlarged intervals of length four centered at $`j`$, $`k\in\mathbb Z`$, $`\lambda_k=(\pi k/2)^2`$. Write $`b_{jk}=a(\chi_j e_{jk})`$. Their localization isometry is $`\mathcal L=\Gamma(\mathcal L_1)`$, $`\mathcal L_1 f=(\chi_j f)_j`$. In original variables the forms are

```math
A_{s,l}=\sum_{j,k}\frac{(1+\lambda_k)^{s+1}}{1+d(j,l)^2+\lambda_k}\, b_{jk}^* b_{jk}
```

with periodic distance $`d`$. For any fixed $`s`$, (2) at order $`s+1`$ implies $`\sup_l\langle A_{s,l}\rangle_N\le C_s`$. Indeed the expectation of $`\sum_k (1+\lambda_k)^{s+1} b_{jk}^*b_{jk}`$ is independent of $`j`$ by translations. Summing over $`j`$ gives at most $`C_s (N+M_{s+1})`$ by the product rule and bounded overlap. Now use $`\sum_j(1+d(j,l)^2)^{-1}\le C`$.

The isolated gas propagates $`A_{s,l}`$ with form bound $`e^{c_s|t|}A_{s,l}`$ (Proposition 2.6). By Lemma 6.8 of the same work a smooth field $`a^\#(f)`$ at the contact acts boundedly in the form norm of $`1+A_{s,l}`$ uniformly in $`l,L`$. Indeed $`A_{s,l}=d\Gamma(K)`$ with $`K`$ the one-body form above. The commutator with the field is, up to sign, $`a^\#(K f)`$, of bounded norm. To see uniformity, use $`\mathcal L_1`$ and bound the multiplier by $`(1+\lambda_k)^s`$ on the finitely many localized pieces of $`f`$. The CAR norm of the field and this commutator bound imply the form-norm estimate, for example by interpolating the Hilbert norm and the graph norm of $`1+A_{s,l}`$. This argument extends by products and to bounded ancillary coefficients. It applies also to adjoints.

In the interaction picture for the non-cold degrees of freedom, the Dyson series with *isolated cold propagation between contact insertions* is therefore bounded in the form norm by $`e^{c_s \tau/2}\sum_{m\ge0}(C_s\tau)^m/m!`$, enlarging constants if necessary. The free factors cost an exponential of the sum of the time intervals. It follows for the driven joint state $`\rho(t)`$ that

```math
1+\sup_l\operatorname{Tr}\rho(t) A_{s,l}\le C_s e^{C_s\tau},\qquad 0\le t\le\tau. \tag{5}
```

The estimate also holds after another free evolution of duration at most $`\tau`$, in either direction. Only $`s=12,26`$ will be needed. The identity on the other factors is implicit.

**Localization of the contact.** Put $`\alpha_t(O)=e^{itH}Oe^{-itH}`$. For a field supported in a unit neighborhood, Proposition 2.8 with exponent four gives an odd approximant on the enlarged Fock space supported on cells within radius $`r`$, $`1\le r\le L/4`$. Its norm is at most $`\|f\|_2`$. The defect $`\mathcal L\alpha_t(a^\#(f))-a^\#_r(t,f)\mathcal L`$ on a vector $`\psi`$ has norm at most

```math
C\|f\|_{H^{12}} e^{C|t|}(1+r)^{-4}
 \big(\|\psi\|^2+\max_l\langle\psi,A_{12,l}\psi\rangle\big)^{1/2}.
```

We use this as a **state-weighted** estimate. With spectators or a purification apply the proposition to the reduced cold state, so the maximum concerns the reduced expectation, not an average of vector-by-vector maxima. It holds for unnormalized states by homogeneity.

For a product of fields telescope the difference, keeping approximants to the left and evolved original fields to the right of each defect. The latter fields have the form-norm bound above by free propagation, and the former are bounded in ordinary norm. The same applies to the adjoint with reversed order (the construction immediately before (6.47) evolves both fields with the same self-adjoint cutoff Hamiltonian, and for bounded small radii one may take both approximants zero). Thus a self-adjoint contact has a common self-adjoint, even approximant $`V_r`$ with

```math
\|(\mathcal L\alpha_t(V)-V_r\mathcal L)\sigma^{1/2}\|_2
 \le C e^{C\tau}(1+r)^{-4} \tag{6}
```

for any of the states $`\sigma`$ just described, $`|t|\le\tau`$. Here the norm is Hilbert–Schmidt. If necessary symmetrize the contact polynomial before approximation. The approximants are supported within $`r`$ plus a fixed contact radius. In particular they commute with any cold polynomial localized on disjoint cells.

## 4. A bounded energy measurement

Decompose $`H=\sum_j h_j`$ as follows. In each cell use $`\sum_k\lambda_k b_{jk}^* b_{jk}`$ for the kinetic part and subtract the one-body multiplication by $`F(x)=\sum_i|\chi_i'(x)|^2`$ in the same cell Fourier basis, i.e. subtract $`\sum_{k,l}\langle e_{jk},F e_{jl}\rangle b_{jk}^* b_{jl}`$. Summing over cells recovers the kinetic energy by differentiation of $`\sum_j\chi_j^2=1`$. Assign to cell $`j`$ the interaction

```math
\frac12\sum_i\int \chi_j(x)^2\chi_i(y)^2 v(x-y)a_x^*a_y^*a_ya_x\,dx\,dy .
```

Only boundedly many $`i`$ near $`j`$ occur. Expanding $`\chi_j(x)a_x`$ and $`\chi_i(y)a_y`$ in their respective Fourier modes gives quartic coefficients bounded by $`\|v\|_\infty/2`$. No assumption about orthogonality of the original smeared fields across cells is necessary.

Let $`h_{j,m}`$ keep all indices of absolute value at most $`m\ge1`$. Uniformly for the initial and final states,

```math
\|h_{j,m}\|\le C m^4,\qquad
 |\langle h_j-h_{j,m}\rangle|\le C e^{C\tau}m^{-12}. \tag{7}
```

Indeed the kinetic sum costs $`O(m^3)`$ in norm, the other terms $`O(m^2)`$ and $`O(m^4)`$ by the CAR. Taking $`l=j`$ in (5) gives $`\langle b_{jk}^* b_{jk}\rangle\le C e^{C\tau}(1+\lambda_k)^{-26}`$. In a normal-ordered quartic expectation apply Cauchy–Schwarz to the two pairs. Either annihilator in a pair can be put on the right by anticommuting. Since each field has norm at most one, the absolute expectation is bounded by the product of the four individual occupations to the power $`1/4`$. Each index thus supplies a summable factor $`O((1+|k|)^{-13})`$. For quadratic expectations use the two square roots. Summing tails proves (7), including the kinetic weights. The expansions hold first on the smooth core and then by these absolute estimates or by form approximation.

**Distant cells.** For $`d_j`$ the periodic distance from the contact center, and $`d_j`$ beyond a fixed constant,

```math
|\Delta\langle h_{j,m}\rangle|
 \le C\tau e^{C\tau}m^4 (1+d_j)^{-4}. \tag{8}
```

In fact the interaction-picture Duhamel formula for the change from the free final expectation gives the integral of

```math
i\,\operatorname{Tr}\rho(t)[V(t),\alpha_{\tau-t}(h_{j,m})] .
```

The cold initial state is stationary, so the free expectation is its initial value. Move the free evolution to the contact and the state to get the commutator of $`\alpha_{t-\tau}(V(t))`$ with $`h_{j,m}`$ in the freely advanced state $`\sigma`$. Intertwine $`h_{j,m}`$ by $`\mathcal L`$. This replaces each $`a^\#(f)`$ by $`a^\#(\mathcal L_1 f)`$, supported on cells meeting the support of $`f`$. The resulting polynomial $`\tilde h`$ has the same $`O(m^4)`$ bound. Choose $`r=\lfloor d_j/3\rfloor`$. It is at most $`L/4`$ and the supports of $`\tilde h`$ and $`V_r`$ are disjoint. In the expectation $`\operatorname{Tr}\sigma \alpha_{t-\tau}(V)h_{j,m}`$ use (6) on the **bra**. Its adjoint term uses the ket. The approximant commutator vanishes and the total error is at most $`2\|\tilde h\|`$ times (6). This proves (8) without differentiating high-frequency cell modes inside a propagation estimate.

Take $`m_j=\lceil(1+d_j)^{1/4}\rceil`$. Equations (7) and (8) then give $`|\Delta\langle h_j\rangle|\le C(1+\tau)e^{C\tau}(1+d_j)^{-3}`$ outside the fixed neighborhood. For $`R`$ containing it define

```math
K_R=\sum_{d_j\le R} h_{j,\lceil R^{1/4}\rceil}.
```

Summing the exterior error and the interior truncation error separately gives

```math
|Q_c-\Delta\langle K_R\rangle|\le C_1(1+\tau)e^{C_2\tau}R^{-2},\qquad
 \|K_R\|\le C_0 R^2. \tag{9}
```

For a radius beyond the box the exterior is empty and the same bounds hold. This avoids any thermodynamic-limit exchange in the heat estimate.

## 5. Entropy production

Let $`\rho_c'`$ be the final cold state and $`\omega_c`$ its initial Gibbs state. Number conservation keeps the state on the same canonical sector. Unitary evolution, the initial product, the return of the engine entropy and the two Gibbs identities give

```math
\beta_c Q_c-\beta_h Q_h
   =D(\rho_c'\|\omega_c)+D(\rho_h'\|\omega_h)+I_{\rm final}
   \ge \tfrac12\|\rho_c'-\omega_c\|_1^2 .
```

Here $`I_{\rm final}`$ is the relative entropy of the final joint state to the product of its marginals, and Pinsker uses natural logarithms. Trace duality gives $`\|\rho_c'-\omega_c\|_1\ge|\Delta\langle K_R\rangle|/\|K_R\|`$ for a nonzero witness. Finally $`W=Q_h-Q_c`$ and $`\eta_C-\eta=T_c(\beta_c Q_c-\beta_h Q_h)/Q_h`$. Substitution of (9) proves (1).

The powers in (9) are convenient choices. The important point is that both the error and the cost of measuring the heat can be controlled at fixed time and fixed spatial radius independently of the total number of modes or particles. Neither a finite local Hilbert space nor a hard speed limit is involved.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
