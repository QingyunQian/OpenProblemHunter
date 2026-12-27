# PC-3547 · Chaotic bosonic field propagation and two periodic-orbit spectral regimes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result and model

Here is one autonomous continuum example. Its interaction is spatially nonlocal and ultraviolet regular. The field has a classical horseshoe, a norm approximation for evolving coherent states uniform as the Fourier cutoff is removed, and two different spectral consequences of periodic motion. At an elliptic family we obtain actual spectrum within $O(N^{-1/2})$ of a quantization rule with an infinite transverse zero-point shift. At a hyperbolic family every bounded real transverse energy offset is possible to $O(1/\log N)$. Thus that family supplies no discrete order-one transverse quantization by itself.

Use a real Bose field on $[0,\pi]$ with normalized Neumann cosine modes, coordinates $q_k,p_k$ and frequencies $\omega_0=\omega_1=1,\ \omega_k=k$ for $k\ge2$. Write $x=q_0,\ y=q_1$, $\rho_k=2^{-k}$ and $f(x)=x^4(x^2-1)^3$. The classical energy is

$$h=\frac{p_0^2+p_1^2}{2}+\frac{(x^2-1)^2}{4}
+\frac{(y+\varepsilon f(x))^2}{2}
+\frac12\sum_{k\ge2}[p_k^2+(k^2+\rho_k(1+x)^2)q_k^2].\tag{1}$$

Take fixed sufficiently small nonzero real $\varepsilon$ as in the homoclinic argument below. The smoothing kernel in (1) couples the mean mode to every higher mode. Even when classical high-mode data are zero, quantum pairs can be produced at arbitrarily high frequencies. The infinite tail contributes to the spectral rule.

On Bose Fock space let $[Q_k,P_j]=i\delta_{kj}$, $a_k=(\sqrt{\omega_k}Q_k+iP_k/\sqrt{\omega_k})/\sqrt2$. Quantize by $q=Q/\sqrt N,\ p=P/\sqrt N$ and multiply (1) by $N$. Keep ordinary Schrödinger ordering in the two low modes and replace each free high-mode oscillator by $k a_k^\dagger a_k$, subtracting only its free vacuum energy. Explicitly the remaining interaction with the high modes is

$$\frac12(1+Q_0/\sqrt N)^2\sum_{k\ge2}\rho_k Q_k^2.$$

The regulator $K$ retains the interaction up to $k=K$ and leaves the tail free. Starting with the tail vacuum this is precisely a finite-mode truncation. A degree-$j$ monomial in unscaled quadratures has coefficient proportional to $N^{1-j/2}$, with $\varepsilon,\rho_k$ fixed. The small parameter is $1/N$. Coherent data with center $(q,p)$ have mean particle number $N\sum_k(\omega_k q_k^2+p_k^2/\omega_k)/2$. This real field uses large occupations and permits number change.

The low-mode potential is confining as a function of $(x,y)$, since bounded potential first bounds $x$ and then $y$. For fixed $N$ the uncoupled low Schrödinger operator plus the free tail has compact resolvent, by discreteness and finite multiplicity below every energy. Adding the positive interaction by increasing closed forms defines $H_N$ with compact resolvent. The form domain is dense by polynomial moments on low-mode Schwartz functions times finite occupation vectors and $\sum\rho_k/k<\infty$. Monotone form convergence gives strong resolvent convergence and hence strong convergence of the unitary groups at each fixed time. Below we bound the approximation **uniformly** before taking this limit.

## A chaotic invariant set

Every finite-mode coordinate subspace containing the first two modes is invariant under the classical dynamics, since the other equations are homogeneous oscillators. On the first two modes and at $\varepsilon=0$, the right homoclinic of the Duffing saddle is $x_h(t)=\sqrt2\,\mathrm{sech}\,t$. Combine it with $y=A\cos(t+\theta)$, $A=1$. At $x=p_0=0$ this periodic orbit persists exactly with transverse equation $\ddot x=x$.

Consider the energy surface $1/4+A^2/2$ in this two-mode subsystem. On a section through the unperturbed homoclinic near $t=0$ use oscillator phase and action. One can take $p_0=0$ there because $\dot p_0\ne0$ at the turning point. The unstable-minus-stable action difference at fixed phase has first-order coefficient

$$M(\theta)= A\sin\theta\int_{\mathbb R} f(x_h(t))\cos t\,dt.$$

Indeed $I=(p_1^2+y^2)/2$ obeys $\dot I=-\varepsilon p_1 f(x)$, so integrating on the two branches from their asymptotic periodic orbit and taking the first variation gives this formula. Smooth local stable and unstable manifolds and their finite-time continuations give smooth section curves. The integrals converge with their first phase derivatives uniformly near zero perturbation by exponential approach to the saddle and the fourth-order zero of $f$ there. This is the autonomous two-degree-of-freedom Melnikov test.

Put $J_j=\int x_h^j\cos t\,dt$ on the real line. Twice integrating the differential identity for $\mathrm{sech}^j t$ by parts gives $J_{j+2}=2(j^2+1)J_j/[j(j+1)]$. Also $J_2=2\pi/\sinh(\pi/2)>0$, by the beta integral. Consequently

$$J_{10}-3J_8+3J_6-J_4=(3949/4536)J_2.$$

The simple zeros give transverse homoclinics for all sufficiently small nonzero $\varepsilon$, and the Smale–Birkhoff theorem gives a horseshoe in the return map. This proves chaos on an invariant set of the field. No assumption of ergodicity in the full phase space is needed.

## Coherent-state propagator including phase

Fix any $m\ge1$ and initial center $z$ supported through $m$. The following holds uniformly for centers of bounded energy in this subspace. Solve the classical equations for $z(t)=(q(t),p(t))$, which stay bounded for all time by (1). Let $\Omega$ be the free vacuum. Use the Weyl convention

$$W_N(z)=\exp(i\sqrt N[p\cdot Q-q\cdot P]),\quad
S(t)=\int_0^t\big[(p\cdot\dot q-q\cdot\dot p)/2-h(z(s))\big]\,ds.$$

Write $B_K(t)$ for the unitary quadratic propagator generated by one half the Hessian of the truncated $h$ along $z(t)$ evaluated on $(Q,P)$, with $k/2$ subtracted for each free high-mode zero-point convention, $k\ge2$. Equivalently, use $k a_k^\dagger a_k$ for its free high part. This is the quantum lift of the classical variational equation with the indicated scalar phase. For $K\ge m$,

$$\left\|e^{-itH_{N,K}}W_N(z)\Omega-
e^{iNS(t)} W_N(z(t))B_K(t)\Omega\right\|
\le C N^{-1/2}(e^{C|t|}-1).\tag{2}$$

All constants here can depend on $m$, the energy bound and $\varepsilon$, independently of $N\ge1$ and $K$.

For example take a final coherent state $W_N(z')\Omega$ supported through $m$. Its leading transition amplitude is

$$e^{iNS(t)}
\langle\Omega_{\le m}|W_N(z')^\dagger W_N(z(t)) B_{\le m}(t)|\Omega_{\le m}\rangle
\prod_{k>m}\langle0_k|B_k(t)|0_k\rangle.\tag{3}$$

The low factor uses the finite joint Hessian. Each independent high factor has instantaneous frequency squared $k^2+\rho_k(1+x(t))^2$. All factors can be evaluated by scalar or matrix classical solutions. For a block with coordinate Hessian $V(t)$ and kinetic Hessian identity solve

$$\ddot U+V(t)U=0,\quad U(0)=1,\quad\dot U(0)=i\,\mathrm{diag}(\omega).$$

The evolved vacuum in coordinates $Q$ is its initial normalization times

$$\frac{\exp(it\sum_{k\ge2\ {\rm in\ block}}k/2)}
{\sqrt{\det U(t)}}\exp\left(\frac i2 Q^\top\dot U U^{-1} Q\right).$$

Use the continuous square root starting at one. The conserved Wronskians give invertibility of $U$, symmetry of $\dot U U^{-1}$ and positive imaginary part. Substitution into the Schrödinger equation verifies the formula. In (3) only Gaussian integrals remain, with Weyl action $\psi(Q)\mapsto e^{i\sqrt N p\cdot(Q-\sqrt N q/2)}\psi(Q-\sqrt N q)$.

To prove (2), conjugate the Schrödinger equation by $e^{iNS}W_N(z(t))$. The constant term cancels by $S$, and the linear terms by Hamilton's equations. The quadratic terms are exactly the generator of $B_K$. On the trial Gaussian the remaining terms in the first $m+1$ modes are a finite polynomial of degrees 3 through 20 with bounded coefficients times $N^{1-j/2}$. The remaining high-mode error is

$$\left(\frac{(1+x)Q_0}{\sqrt N}+\frac{Q_0^2}{2N}\right)
 \sum_{m<k\le K}\rho_k Q_k^2.$$

The finite block's fundamental matrix is bounded by $C e^{C|t|}$, by bounded coefficients. For $k>m$ use the variables $(\sqrt k Q_k,P_k/\sqrt k)$. The free matrix is skew-symmetric and the perturbation norm at most $C\rho_k/k$. Hence its fundamental matrix is bounded by $\exp(C|t|\rho_k/k)$. Taking Gaussian moments, every required fixed-degree low-mode moment grows at most exponentially and $\|Q_k^2 B_k(t)|0_k\rangle\|\le C e^{C|t|}/k$. The triangle inequality and the convergent weighted sum give residual norm $\le C e^{C|t|}/\sqrt N$. Integrating by unitarity proves (2).

Duhamel comparison of $B_k$ with its free oscillator on the vacuum also gives $\|(B_k-1)|0_k\rangle\|\le C|t|\rho_k/k$. Thus the product in (3) exists with absolute control of the factors' departures from one. The same telescoping estimate gives norm convergence on the vacuum. After removing the regulator, the error for (3) evaluated with factors only through $K$ against the **exact continuum amplitude** is at most

$$C N^{-1/2}(e^{C|t|}-1)+C|t|\sum_{k>K}2^{-k}/k.\tag{4}$$

In particular $|t|\le c\log N$ with $cC<1/2$ and $K\ge m+\lceil\log_2 N\rceil$ gives vanishing absolute error. This controls coherent states including those centered on the chaotic invariant set. Exponentially small off-center amplitudes need not have small relative error.

## Spectral consequences of two families of period $2\pi$

For $b=0,1$, set $x=b,\ p_0=0$, all high coordinates zero and let $y$ oscillate with action $I>0$. Both are exact solutions since $f$ vanishes to at least third order. The linear transverse frequencies in modes $k\ge2$ are

$$\nu_k(b)=\sqrt{k^2+\rho_k(1+b)^2},\quad
D_b=\tfrac12\sum_{k\ge2}(\nu_k(b)-k).$$

Here $D_b$ converges with tail bounded by $(1+b)^2\sum_{k>K}\rho_k/(4k)$. Use the product ground state of these transverse oscillators. It exists in the original Fock space since the squeeze parameters $\tfrac12\ln(\nu_k/k)$ are summable. Its weighted quadratic moment $\|(\sum\rho_k Q_k^2)\psi\|$ is finite by the same summability estimate as for (2). The excited low oscillator is the $n$th unit-frequency eigenstate in $Q_1$, with $I=(n+1/2)/N$ in a fixed compact subset of $(0,\infty)$. This is the longitudinal action rule $\oint p_1\,dy=2\pi(n+1/2)/N$.

**Elliptic case.** For any fixed transverse index $j\ge0$ take the $j$th oscillator state in $Q_0-\sqrt N$ with frequency $\sqrt2$. Then

$$\operatorname{dist}\left(n+\tfrac12+\sqrt2(j+\tfrac12)+D_1,\ \operatorname{spec}H_N\right)
 \le C_j N^{-1/2}.\tag{5}$$

Indeed write $Q_0=\sqrt N+X$. The well potential is $X^2+X^3/\sqrt N+X^4/(4N)$. The mixed term $\varepsilon\sqrt N Q_1 f(1+X/\sqrt N)$ has norm $O(N^{-1/2})$ on the trial state because $\|Q_1|n\rangle\|=O(\sqrt N)$ and the zero is cubic. The squared $f$ term is smaller. The difference of the high-mode potential from its frozen value has norm $O(N^{-1/2})$ by the weighted moment bound. The residual estimate and the spectral theorem prove (5), including the infinite zero-point correction. The estimates are uniform on truncated products, and the infinite product satisfies the operator equation with the convergent residual by testing the closed form on its core, or directly by the square-summable Gaussian oscillator derivatives and summable interaction terms.

**Hyperbolic case.** For each bounded real $\mu$, uniformly on compact intervals,

$$\operatorname{dist}\left(N/4+n+\tfrac12+D_0+\mu,\ \operatorname{spec}H_N\right)
\le C/\log N.\tag{6}$$

Here the transverse low oscillator is inverted, $(P_0^2-Q_0^2)/2$. Rotate canonically to $u=(P_0+Q_0)/\sqrt2,\ v=(P_0-Q_0)/\sqrt2$, so it is $(uv+vu)/2=-i(u\partial_u+1/2)$. This rotation is unitary by ordinary harmonic oscillator evolution. In the $u$ representation take, for $T=(\log N)/8$,

$$\psi_T(u)=T^{-1/2}u^{-1/2+i\mu}\chi((\log u)/T),\qquad u>0,$$

zero elsewhere, with a fixed smooth $\chi$ of unit $L^2$ norm supported inside $(-1,1)$. The measure $du/u$ gives norm one and residual $\|\chi'\|/T$ at energy $\mu$. Any word of degree $j$ in $u,v$ has norm on this state at most $C_j e^{jT}$ for $T\ge1$, by differentiation on its support. Hence the well remainder $Q_0^4/(4N)$ and the coupling $\varepsilon\sqrt N Q_1 f(Q_0/\sqrt N)$ have norms $O(N^{-1+4/8})$ or smaller since $f$ starts at degree four. The squared term is smaller and the frozen high-mode error is $O(N^{-1/2+1/8})$. This proves (6) on the same occupation scale. The transverse trial states shrink to the orbit in scaled position and momentum. The logarithmic support scale is compatible with short semiclassical times and can be reduced by replacing $1/8$ with any smaller positive constant.

Equations (5) and (6) concern inclusion near true energy levels, without asserting a multiplicity count or assigning every eigenstate to an orbit. An elliptic branch gives discrete transverse labels while hyperbolicity permits a continuum of offsets at fixed order within a shrinking error. A complete unsmoothed global trace formula is outside these conclusions.
