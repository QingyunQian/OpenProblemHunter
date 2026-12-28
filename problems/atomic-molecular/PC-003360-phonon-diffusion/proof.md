# PC-003360 | An all-coupling lower bound on imaginary-time diffusion in the dipolar crystal phonon Hamiltonian

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Scope.** For Eq. (5) of Matveeva and Giorgini, retain the continuum impurity, the full static periodic potential, both acoustic branches and the linear, normal-process phonon coupling. For every fixed positive layer separation, the zero-temperature diffusion mass exists and is finite, without a small-coupling or tight-binding assumption. The estimate can become extremely weak at small separations. This settles the harmonic model in the question's suggested first step. The original fermionic Hamiltonian, which need not reduce to this model at short distance, remains open.

## Setup and infrared test

Set $\hbar=1$, use a stable Bravais crystal with translation lattice $\mathcal L$, and write its static potential as
$U(x)=\sum_{R\in\mathcal L}D(|x-R|^2-2\lambda^2)/(|x-R|^2+\lambda^2)^{5/2}$.
It is periodic and bounded at each $\lambda>0$ by summability. For phonons use the convention $g_{qs}e^{iqx}a_{qs}+{\rm h.c.}$ and write $\int d\mu$ for the Brillouin-zone integral with branch sum, absorbing normalization into $g$. Assume
\[
 A=\int |g|^2/\omega\,d\mu<\infty,\qquad B=\int |g|^2/\omega^2\,d\mu<\infty .
\]
In the stated model $g$ is proportional to $q\cdot e_{qs}\,V_q/\sqrt{\omega_{qs}}$, $V_q=-2\pi D|q|e^{-|q|\lambda}$. With acoustic speeds bounded below, $|g|^2=O(|q|^3)$ in two dimensions. Both tests pass. The uniform translation zero mode is removed. There are no other soft points.

With vacuum phonons on the two end faces of an imaginary-time slab and constant impurity state on the primitive cell, Gaussian elimination gives Brownian paths of coordinate variance $t/m$, starting uniformly modulo the cell with free endpoint, tilted by
\[
 \exp\left[-\int U(X_t)dt+
 \int_{s<t}ds\,dt\int d\mu\, |g|^2e^{-\omega(t-s)}
 \cos(q\cdot(X_t-X_s))\right].
\]
Indeed each time-ordered vacuum contraction gives the exponential covariance and opposite plane-wave factors, with opposite $q$ making it real. Absolute integrability on finite slabs follows from $A$. Use unwrapped displacement throughout. We bound the variance on an arbitrary interior time interval of length $T$ uniformly in both end margins.

## Free winding increments survive dressing

Add 1 to the cosine, changing normalization only. Expand the exponential into positive interval weights. Given a trajectory, the marked intervals form a Poisson process of intensity
\[
 ds\,dt\,d\mu\, |g|^2e^{-\omega(t-s)}
 [1+\cos(q\cdot(X_t-X_s))],\quad s<t .
\]
This is the conditional law under the augmented measure obtained by multiplying the Brownian and static weights by products of the displayed factors and summing with $1/k!$. Its intensity is bounded by twice the kernel without the bracket. A block of length $b>0$ is untouched by every marked interval with conditional probability at least
\[
 P_b=\exp[-2(bA+B)].
\]
Intervals starting inside the block cost at most $2bA$ in mean. Those crossing its left edge cost at most $2B$ by integrating the two half-lines. This argument needs no independence between vacancies.

Partition the observation interval into $\lfloor T/b\rfloor$ such blocks. Given all marks, condition on the positions modulo the lattice at block boundaries and on all paths outside untouched blocks in local lifts (record each outside displacement, without fixing the total winding). Changing a free block winding translates all later segments by a lattice vector. No interaction interval can see the change because none straddles that block, and $U$ is periodic. Thus the free windings are independent. For cell displacement $z$ chosen in a compact fundamental domain and lattice winding $w$, their conditional weights are
\[
 e^{-m|z+w|^2/(2b)}
 \,{\mathbb E}_{\rm bridge}\exp[-\int_0^b U(X_t)dt].
\]
The bridge factor lies between $e^{-b\sup U}$ and $e^{-b\inf U}$. For a primitive basis $a_1,a_2$, a common positive lower bound for the probabilities of $w=0,a_1,a_2$ is
\[
 p_b=e^{-b\,{\rm osc}(U)}
 \frac{\min_{z,w\in\{0,a_1,a_2\}}\exp[-m|z+w|^2/(2b)]}
 {\sup_z\sum_{w\in\mathcal L}\exp[-m|z+w|^2/(2b)]},
\]
where in both extrema $z$ ranges over the full compact cell and only the numerator winding is restricted. For every unit vector $v$, use half the mean squared difference of two independent copies to bound the conditional variance below by $p_b^2\sum_j(v\cdot a_j)^2$. The law of total variance yields
\[
 \operatorname{Var}[v\cdot(X_T-X_0)]\ \ge\
 \lfloor T/b\rfloor P_b p_b^2\sum_j(v\cdot a_j)^2 .
\]
Here time zero denotes the start of the observed subinterval. The inequality is uniform in slab size and applies directly to the thermodynamic phonon integral.

## Existence of the bulk diffusion coefficient

The following details avoid assuming that an endpoint estimator automatically equals its stationary counterpart. Let $Z_t$ be the preceding slab normalization and $f_t(x)$ its weight averaged over paths starting at $x$. The pair action across a cut is bounded in absolute value by $B$. Cutting at a fixed length $b$ and using the bounded static and pair weights on that block, together with the positive minimum and finite maximum of the free heat kernel on the compact torus at $b$, gives
$c Z_{t-b}\le f_t(x)\le C Z_{t-b}$ for $t\ge b$. Cutting at the midpoint and reversing the first half then gives $Z_{2t}\le e^B\int f_t^2\le C' Z_t^2$ with normalized cell measure.

For clarity the zero-quasimomentum transfer Hamiltonian acts on periodic cell functions tensored with phonon Fock space. Removing the phonon plane waves by the translation to the impurity frame gives
\[
 H(p)=(-i\nabla_x+p-P_{\rm ph})^2/(2m)+U(x)+H_{\rm ph}+\phi(g).
\]
The condition $A<\infty$ ensures the field is infinitesimally form bounded relative to $H_{\rm ph}$, and the cell trial vector $\psi$ is constant times vacuum. Then $Z_t=\langle\psi,e^{-tH(0)}\psi\rangle$. The ratio $Z_t^2/Z_{2t}$ bounded away from zero implies an atom at the lower edge $E$ of this vector's spectral measure. Indeed the normalized filtered vector $e^{-tH(0)}\psi/\sqrt{Z_{2t}}$ concentrates in every edge neighborhood while retaining positive overlap with $\psi$. Hence it converges to the normalized edge projection $\Phi$. In the real Gaussian field representation the semigroup preserves positivity by the Brownian and oscillator representation, including the simultaneous translations of the field, and $\psi$ represents the constant 1. Thus this edge is also the spectral bottom, since bounded functions dominated in modulus by a multiple of 1 are dense and their diagonal semigroup elements are bounded by that multiple squared times $Z_t$.

Inserting $e^{ip\cdot(X_T-X_0)}$ on the observed window shifts the kinetic momentum there (the sign of $p$ is immaterial by inversion). Sending both margins to infinity gives the characteristic function
\[
 G_T(p)=\langle\Phi,e^{-T(H(p)-E)}\Phi\rangle .
\]
Second moments pass to this limit. Indeed the Brownian increment on a fixed window has uniformly bounded fourth moment after tilting: remove interactions touching that window at bounded multiplicative cost using $TA+B$ and $T\|U\|_\infty$, and use the uniform comparability of the outside $f_t$ factors. The same reasoning gives continuity at $p=0$. Time reversal ensures zero mean.

For fixed $p$, $1-G_T(p)$ is concave in $T$ by the positive spectral measure, irrespective of a gap. Hence its rescaled limit as $p=\epsilon v\to0$, $2(1-G_T(\epsilon v))/\epsilon^2$, is a concave variance vanishing at zero. Dividing by $T$ gives a nonincreasing quantity. The limit exists and
\[
 0<\frac{P_b p_b^2}{b}\sum_j(v\cdot a_j)^2
 \le \frac1{m^*_v}=\lim_{T\to\infty}\frac{\operatorname{Var}(v\cdot\Delta X_T)}{T}
 <\infty.
\]
This uses precisely the diffusion definition. No analytic isolated dispersion branch is assumed.

## Interpretation

The mechanism is the positive fraction of time blocks free of long-range phonon marks, each admitting bounded-probability winding through the static barriers. Large barriers can suppress this probability exponentially. A finite inverse mass of order 0.006 is compatible with the theorem. It is not a prediction of that number. Umklapp linear couplings with position-dependent amplitudes, anharmonicity, and a liquid bath are outside the proof. In particular the full fermionic path measure is not obtained by the positive interval expansion. There is no localized zero-temperature phase to continue to positive temperature in the model proved here.
