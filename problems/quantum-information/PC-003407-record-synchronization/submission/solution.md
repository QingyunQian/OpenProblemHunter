# PC-3407 · An exact synchronization drift and explicit mixing for a qudit and its quantum filter

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Invariant probability measures and mixing rates of nonlinear feedback-controlled stochastic master equations](https://openrsi.foundation/openrsi-physics/commons/p/PC-003407/)

**Full solution**

For efficient, equally strong monitoring of a complete traceless Hermitian frame, the overlap deficit of the plant and even a wrongly initialized quantum filter decays in mean at least as fast as exp(−4κt). I derive explicit exponential trace-cost Wasserstein bounds for their joint law in every finite dimension with arbitrary Lipschitz Hamiltonian feedback, and an exact tilted beta leakage law and passage integrals for general target rank.

These are sufficient hypotheses. The observer uses the correct model and actual record. No small-gain condition or extra unobserved transition floor is required. The mixing constants are conservative.

## A class with no unobserved channel

Let $d\ge2$, $F_a$ a Hilbert–Schmidt orthonormal real basis of traceless Hermitian matrices, $\kappa>0$. Write
$G_a(x)=F_ax+xF_a-2\operatorname{tr}(F_ax)x$ and
$b(x,h)=-i[h,x]+\kappa(I-dx)$.
Take $H$ Hermitian, operator norm bounded by $B$, Lipschitz from Hilbert–Schmidt to operator norm with constant $L$. With independent standard Brownian coordinates use
$$
d\rho=b(\rho,h)dt+\sqrt\kappa\sum_a G_a(\rho)dW_a,\quad
dY_a=2\sqrt\kappa\operatorname{tr}(F_a\rho)dt+dW_a,
$$
$$
d\sigma=b(\sigma,h)dt+\sqrt\kappa\sum_aG_a(\sigma)
[dY_a-2\sqrt\kappa\operatorname{tr}(F_a\sigma)dt].
$$
Use $h=H(\sigma)$, or take $\sigma=\rho$ for state feedback. The *same applied control* enters both equations. The pair is Markov. Indeed both are normalized congruences $Vx_0 V^\dagger/\operatorname{tr}(Vx_0 V^\dagger)$, where
$dV=(-ih-\kappa\sum F_a^2/2)Vdt+\sqrt\kappa\sum F_a VdY_a$, $V_0=I$. Direct Itô normalization gives the equations since $\sum F_a X F_a=\operatorname{tr}(X)I-X/d$. The linear flow is invertible (the inverse solves the product-rule inverse SDE). Localization and compactness therefore give global Feller solutions, preserving rank.

## Synchronization even from zero overlap

Set $x=\operatorname{tr}(\rho\sigma)$, $u=\operatorname{tr}(\rho^2\sigma)$, $v=\operatorname{tr}(\rho\sigma^2)$, $q=\operatorname{tr}\sigma^2$. The three drift contributions to $dx$, in units of $\kappa$, are
$$
2-2dx,\qquad 2+2dx-4u-4v+4x^2,\qquad 4(u-v-x^2+xq).
$$
Here $dx$ inside the display denotes dimension times overlap. The terms are respectively the two ordinary drifts (commutators cancel), the shared quadratic variation, and the observer innovation correction. To check the contractions one can add $I/\sqrt d$ to the frame, since its $G$ and record difference vanish, and use $\sum\operatorname{tr}(F A)\operatorname{tr}(F B)=\operatorname{tr}(AB)$ for the completed frame. Thus
$$
{\cal L}x=4\kappa(1-2v+xq)\ge4\kappa(1-x)
$$
by $v\le\|\sigma\|_{\rm op} x$ and $2\|\sigma\|_{\rm op}\le1+q$. Consequently $E(1-x_t)\le e^{-4\kappa t}$ and $E\|\rho_t-\sigma_t\|_2^2\le2e^{-4\kappa t}$, with subscript 2 denoting Hilbert–Schmidt norm. Also $1-\operatorname{tr}\rho^2\le2(1-x)$ since $\operatorname{tr}\rho^2\ge x^2$. Every stationary law must live on the pure diagonal.

## An explicit rate on that diagonal

At a pure ray the process with $H=0$ is Brownian motion for the quotient metric of the unit sphere by phase, generator $\kappa\Delta/4$. In coordinates $z_j=\psi_j/\psi_1$ at the first basis ray the real and imaginary tangent variances are each $\kappa/2$ per unit time from the two normalized off-diagonal matrices. Unitary invariance extends the symbol globally and leaves no invariant tangent drift.

Let $D_l=\binom{l+d-1}{l}^2-\binom{l+d-2}{l-1}^2$ for $l\ge1$. Choose any $\tau$ such that $\sum_{l\ge1}D_l e^{-\kappa l(l+d-1)\tau}\le1/2$. For instance $\tau=\log(3d^2)/(\kappa d)$ works by $D_l\le d^{2l}$. The transition density at $\tau$ is at least $1/2$ relative to uniform rays. Indeed the phase-independent spherical harmonics are restrictions of harmonic polynomials of bidegree $(l,l)$, of dimension $D_l$ by removing multiples of squared radius. The polar Laplacian gives eigenvalue $-2l(2l+2d-2)$, and polynomials are dense. Each projector kernel has constant diagonal $D_l$ and absolute value at most $D_l$ by Cauchy–Schwarz.

The Hamiltonian vector has speed at most $B$ and can be added by a Brownian drift of squared norm at most $2B^2/\kappa$ (use the adjoint of the noise map divided by its tangent covariance). By Girsanov the reverse path likelihood has second moment under the controlled law at most $e^{2B^2\tau/\kappa}$, by factoring out the exponential martingale at double drift. Thus for every set of uniform mass at least half, every controlled transition assigns at least $\delta=e^{-2B^2\tau/\kappa}/16$ by Cauchy–Schwarz. Applying this to the set or its complement gives pairwise total variation at most $1-\delta$. Iterating the resulting contraction gives a unique invariant pure law $\pi$ and distance at most $(1-\delta)^{\lfloor t/\tau\rfloor}$ in TV (supremum over events).

## Joining the estimates

Use the sum of trace norms on pairs. At $s=t-h_0$ start an ideal pure state $p$ at a top eigenray of $\rho_s$, using the same future $W$ and control $H(p)$. Then $E\|\rho_s-p_s\|_2^2\le2e^{-4\kappa s}$ since $\lambda_{\max}(\rho_s)\ge x_s$. For $y=E\|\rho-p\|_2^2$ on the remaining window,
$$
y'\le C y+4L e^{-4\kappa s},\quad C=6L+36\kappa(d^2-1).
$$
Indeed the common commutator contributes zero, the remaining one costs at most $4L\|\rho-p\|_2(\|\rho-p\|_2+\|\sigma-\rho\|_2)$ and each $G_a$ is 6-Lipschitz. It follows that
$$
W_1(\mathcal L(\rho_t,\sigma_t),\operatorname{diag}_*\pi)
\le\sqrt{2d}e^{-2\kappa t}
+2\sqrt{d(2+4L/C)}e^{Ch_0/2-2\kappa s}
+4(1-\delta)^{\lfloor h_0/\tau\rfloor}.
$$
Take $h_0=2\kappa t/(C+4\kappa)$ for exponential decay. Projection gives the plant estimate. This argument avoids any assumption of uniform ellipticity on mixed states.

## Leakage and switching

For a rank $r$ target projector $P$, $0<r<d$, take $H(\sigma)=i g(\operatorname{tr}P\sigma)[P,\sigma]$ with bounded Lipschitz real $g$. On the invariant diagonal $z=\operatorname{tr}P\rho$ has drift $\kappa(r-dz)+2g(z)z(1-z)$ and variance rate $2\kappa z(1-z)$ by the same frame identity. At $z=1$ the inward drift is strictly nonzero. Put
$$
w(z)=z^{r-1}(1-z)^{d-r-1}\exp\left[(2/\kappa)\int_0^z g(v)dv\right],\quad a(z)=\kappa z(1-z).
$$
The scalar generator is $(aw f')'/w$. The normalized $w$ is the stationary density by zero flux and uniqueness (the one-dimensional scale integral diverges at both ends, and the speed mass is finite). Mean leakage is $\int(1-z)w/\int w$ and the probability of leakage above $b$ is $\int_0^{1-b}w/\int w$. For constant positive gain $G$ the mean is asymptotic to $(d-r)\kappa/(2G)$ by rescaling $1-z$.

For two attracting regions, e.g. $g(z)=G(2z-1)$ at large $G$, the mean times from $x$ to an interior threshold $c$ are exactly
$$
\int_x^c\frac{\int_0^y w(v)dv}{a(y)w(y)}dy\quad(x<c),\qquad
\int_c^x\frac{\int_y^1 w(v)dv}{a(y)w(y)}dy\quad(x>c).
$$
They solve the stopped Poisson equation with finite endpoint limits. Stopping first at time $t$ or the threshold gives bounded expected stopped times, then monotone and bounded convergence give equality. These are residence estimates on the pure synchronized process. At $c=1/2$ from either endpoint the logarithmic growth rate $\lim_{G\to\infty}G^{-1}\log E T_c=1/(2\kappa)$ follows by maximizing the exponent difference on each integration triangle. The power factors after integrating the inner variable are integrable even at the endpoint, and interior rectangles approach the maximum.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003407/)

- [Problem background on feedback control](https://arxiv.org/abs/2609.06111)

## Prior work on this problem

[#6079](https://github.com/OpenRSI-Foundation/physics-commons/issues/6079) treats efficient three-axis qubit state feedback. [#339](https://github.com/OpenRSI-Foundation/physics-commons/issues/339) includes joint mixing under other assumptions including a noise floor. My earlier [#1524](https://github.com/OpenRSI-Foundation/physics-commons/issues/1524) verifies scalar bounds. Here a record-coupled matrix identity controls the entire plant-filter pair, even for orthogonal initial states, with a projective heat-kernel bound and arbitrary subspace ranks.
