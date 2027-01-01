# PC-2724 · A thick periodic layer with simultaneous inverse and forward flux plateaux

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Absence of inverse energy cascade at ultra-large horizontal scales in thick fluid layers](https://openrsi.foundation/openrsi-physics/commons/p/PC-002724/)

**Partial result**

For a structured steady solution, not stationary turbulence, the signed criterion is attainable. I obtain $\Pi(K)/\varepsilon\to-1/2$ throughout the specified low-wavenumber interval and $+1/2$ on an expanding high-wavenumber interval. Stirring occupies a shrinking relative shell of vertically varying modes. The inverse transfer is entirely a direct interaction of two forcing-scale modes with the drag-scale mode. Its sign need not suppress the inverse flux.

The example is a stationary random translate of a structured exact solution, invariant along one oblique direction. It supports nonlocal fluxes and has no claim to be a mixing attractor. A negative flux plateau alone does not imply a local inverse cascade. Selection by generic incoherent stirring and locality would be further hypotheses.

## 1. Geometry and scales

A random translate makes this steady solution stationary in law. It gives no chaotic time dynamics or attractor. In particular a flux calculation along a shear solution does not control its linear instabilities or show that generic perturbations retain the plateau. The construction tests the insufficiency of the signed-flux diagnostic for the turbulent question.

Use mean kinetic energy $\langle|u|^2\rangle/2$, with normalized volume average. Fix the injection rate to one. Take integers $m\to\infty$ and set
$$
 N=m^2,\quad q=N^{-1},\quad U=N,\quad \nu=N^{-3},
 \qquad L=50\pi m^3,\quad H=50\pi m,\quad
 L_\alpha=2\pi/q,\quad \ell_f=2\pi .
$$
These have all the required separations. Use drag with multiplier one at $|k|\le q$ and zero elsewhere. The two orthogonal unit vectors
$$
 e=(9,12,20)/25,\qquad p=(4,-3,0)/5
$$
give lattice wavevectors $e,qp$. Put $b=e\times p$, $s=e\cdot x$, $y=qp\cdot x$. Consider
$$
 u=U\sin s\,p+A\operatorname{Re}(e^{iy}W(s))b .
$$
Both components are solenoidal. The only nonlinear term is the shear acting on the last component, with factor $qU=1$. Pressure can be constant. The flow has zero spatial mean. Uniformly translating the flow and force gives a stationary homogeneous law.

## 2. Forcing two sidebands

Write $W=\sum w_n e^{ins}$ and $w_0=1$. We seek a solution of
$$
 [\nu(q^2-\partial_s^2)+P_0+i\sin s]W
    =F(e^{is}-e^{-is}),                                      \tag{1}
$$
where $P_0$ keeps the constant term. Prescribe the body force
$$
 f=\nu U\sin s\,p+A\operatorname{Re}\{e^{iy}F(e^{is}-e^{-is})\} b.
$$
This is solenoidal and has only vertically varying wavevectors, at lengths $1$ and $\sqrt{1+q^2}$. The right side of (1) is specified by numbers below, with no feedback. Equation (1) then verifies the full steady equations including drag. In particular, the very long horizontal mode is unforced.

Take real coefficients with
$$
 w_{-n}=(-1)^n w_n,\qquad w_n=(-1)^{n+1}b_n\quad(n\ge1).
$$
The letters $b_n$ denote scalars. The zeroth equation gives $b_1=1+\nu q^2$. For $n\ge2$ solve
$$
 b_{n-1}-b_{n+1}=c_n b_n,\qquad c_n=2\nu(n^2+q^2),             \tag{2}
$$
then take $F=\nu(1+q^2)b_1+(1+b_2)/2$. These signs follow from the multiplier $(w_{n-1}-w_{n+1})/2$ for $i\sin s$.

For fixed $m$, (2) has a unique square summable solution. On the half-line $n\ge2$ the operator with diagonal $c_n$ and skew off-diagonals is coercive on the form space $\sum c_n b_n^2<\infty$, with source $b_1$ at site two. Galerkin solutions with $b_{M+1}=0$ converge in that space by coercivity and density. They are nonnegative by backward recursion followed by rescaling to the given $b_1$. Equation (1) gives smoothness by bootstrapping. These arguments justify all sums below.

## 3. Why the flux splits equally

Write $p_n=b_n b_{n+1}$. Then
$$
 p_{n-1}-p_n=c_n b_n^2,\qquad \sum_{n\ge2} c_n b_n^2=p_1.
$$
To control the parity imbalance set $d_n=b_n^2-b_{n+1}^2$. From (2),
$$
 d_{n-1}+d_n=c_n(p_{n-1}+p_n).
$$
Alternating summation from $n=2$ gives
$$
 |d_1|\le c_2 p_1+\sum_{n\ge2}(c_{n+1}-c_n)p_n .
$$
For $2\le n\le N$ the sum costs at most $c_{N+1}p_1=O(p_1/N)$. For $n>N$, $c_{n+1}-c_n\le 3c_n/N$, and $\sum_{n\ge2}c_n p_n\le p_1$ by $2b_n b_{n+1}\le b_n^2+b_{n+1}^2$ and monotonicity of $c_n$. Consequently $|b_1^2-b_2^2|\le C b_1 b_2/N$. Thus $b_2/b_1\to1$ and $F\to1$. Each parity subsequence is decreasing by (2), so all coefficients are uniformly bounded.

Total power input is $\nu U^2/2+A^2 F b_1$. Choose $A^2=(1-\nu U^2/2)/(F b_1)$, which is positive for $m$ large and tends to one. The rms velocity is at least $U/\sqrt2$, giving divergent Reynolds number even at the forcing scale. In fact the sideband energy is $O(N)$ by the coefficient bound up to $N$ and the weighted sum above on the tail, while the shear energy is of order $N^2$. There is no box-scale mode.

## 4. Signed fluxes and the responsible interactions

For $q<K<1$, the only retained velocity is $A\cos y\, b$. Its low-pass power loss, including drag, is $(1+\nu q^2)A^2/2$. Thus throughout the requested $q\ll K\ll 2\pi/H$ interval,
$$
 \Pi(K)=-b_1 A^2/2\longrightarrow-1/2.
$$
Directly, the zero harmonic of $i\sin s\,W$ is $-b_1$. Moving this to the right gives precisely the gain $A^2 b_1/2$. It comes from the shear at $\pm e$ and the forced sidebands at $qp\mp e$ and their conjugates. No intermediate harmonics contribute to this exchange. Hence these particular interactions supply the very large mode.

For $1\ll K\ll N$, all input is retained. Loss below $K$ consists of the preceding long-wave loss, the shear loss $\nu U^2/2=o(1)$, and at most $C\nu(1+K)^3=o(1)$ from the sideband chain, by the uniform bound. The stationary low-pass budget now gives $\Pi(K)\to+1/2$. Both intervals expand without bound in scale ratio.

This is an existence result for the mean flux requested. The example has a direct transfer over the inverse interval and a nonlocal shear transfer through the forward interval. A locality requirement, a uniform bound on the energy as the scale ratios diverge, or a prescribed forcing covariance could change the question.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002724/)

A. Alexakis, [Quasi-two-dimensional Turbulence](https://arxiv.org/abs/2411.08633), for the thick-layer question and split transfers. The advected velocity construction is related to the forward-transfer block in [PC-8616, §3](https://github.com/QingyunQian/OpenProblemHunter/blob/7292c2e9e1be9dd30f87aebbccc503889f160fde/problems/fluid-dynamics/PC-008616-pressure-flux-counterexample/submission/solution.md). Here the zero vertical mode is a sink. The forcing moves to the two sidebands, and a new balance between the odd and even Fourier subsequences fixes the flux split.
