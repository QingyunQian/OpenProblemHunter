# PC-7832 · A nonperturbative Gaussian basin and a continuum of subsequential diffusivities for the full gain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Infrared stability of the full two-dimensional Wilson–Cowan gain](https://openrsi.foundation/openrsi-physics/commons/p/PC-007832/)

**Partial result**

For a two-dimensional microscopic Fourier cutoff I prove dynamic Gaussian convergence whenever the positive bounded gain derivative is asymptotically constant on multiplicative field windows. Both tails must use the same running value. The effective diffusivity on scale $L$ is $G'(\sqrt{\log L})+o(1)$ in time units with $\tau=1$. An entire perturbation arbitrarily small in global derivative norm, preserving $g_1$ and any prescribed finite Taylor jet, can instead yield an interval of distinct Gaussian subsequential limits. The estimates use the full nonlinear stochastic dynamics.

This is a rigorous basin and nonconvergence result in a specified cutoff and scaling, covering transient white drive and the stationary mean-zero sector. It does not decide existence of interacting limits for all stable gains. Derivatives with persistent variation on multiplicative windows, polynomially growing diffusivity and degenerate diffusion remain outside the theorem.

## 1. A class with completely determined infrared limits

Consider $\partial_t h=\Delta G(h)+\sigma\xi$ in two dimensions with $\sigma>0$ and space-time white noise. Time has been rescaled to remove $\tau$, absorbing the noise factor in $\sigma$. Use a periodic square of side $L$ with fixed microscopic Fourier cutoff in physical units. After $x=L X$, $t=L^2 T$, the field carries no power of $L$ and the noise retains its strength. In macroscopic coordinates the model is exactly
$$
 dh_L=-A P_L G(h_L)\,dt+\sigma P_L\,dW,\qquad A=-\Delta_{\mathbb T^2},             \tag{1}
$$
where $P_L$ keeps $|k|_\infty\le L$ on the unit torus. Take integer $L\to\infty$. There are two versions.

* Start from zero, including **all** noise modes, on any fixed macroscopic time interval.
* Project out the constant mode and take the stationary mean-zero law. Pinning is necessary for stationarity because the unrestricted average is Brownian.

Assume $G\in C^1$ with $0<m\le G'\le M<\infty$. Suppose for every $0<c<C<\infty$,
$$
 \sup_{c\le |y|\le C}|G'(Ry)-G'(R)|\longrightarrow0 \qquad(R\to\infty).           \tag{2}
$$
In particular this holds if $G'$ has the same positive limit at both ends, regardless of the size or shape of its variation at bounded field values. The sign of $y$ matters in (2).

**Theorem.** Put $R_L=\sqrt{\log L}$ and $a_L=G'(R_L)$. Couple (1) with the linear model $X_L$ of diffusivity $a_L$ using identical noise, initial or stationary convention, and cutoff. For each fixed trigonometric test polynomial $\varphi$ and time $t$,
$$
 \mathbb E |\langle h_L(t)-X_L(t),\varphi\rangle|^2\to0 .                        \tag{3}
$$
In fact the difference tends to zero in probability in $C([0,T],H^{-s})$ for every $s>3$. The subsequential infrared laws are precisely the stochastic heat equations with diffusivity a cluster value of $a_L$. This includes temporal correlations and joint mode laws. No interaction remains at a limit point in this class. Convergence to one fixed Gaussian law in these time units occurs exactly when $a_L$ converges. If separate time and amplitude normalizations identify diffusivities, the entire family is Gaussian modulo those normalizations.

The argument uses an energy comparison at the diverging pointwise fluctuation scale and a second estimate at the order-one scale of macroscopic observables. The first estimate alone would not give (3).

## 2. Pointwise scale of the nonlinear solution

Use normalized spatial measure. Write $\|z\|_{-1}^2=\langle z,A^{-1}z\rangle$ for mean-free fields. For finite $L$ the drift is Lipschitz. In the pinned model two solutions with the same noise satisfy
$$
 \tfrac12 \partial_t\|h-\tilde h\|_{-1}^2
 =-\langle h-\tilde h,G(h)-G(\tilde h)\rangle
 \le-m\|h-\tilde h\|_2^2.
$$
The same inequality holds for different full fields of equal mean. The pinned stationary pair driven by common two-sided noise is well-defined. Indeed the quadratic Lyapunov inequality from Itô's formula has finite forcing trace at each cutoff, and synchronous contraction is exponential by Poincaré. Starting from zero in the distant past is Cauchy in mean square at fixed $L$, giving uniqueness and spatial stationarity.

The linear point variance in the pinned stationary version is
$$
 S_L^2=\frac{\sigma^2}{8\pi^2 a_L}\sum_{0<|k|_\infty\le L}|k|^{-2}\asymp\log L.
$$
For the transient version multiply the summands by $1-\exp(-8\pi^2 a_L |k|^2t)$ and add $\sigma^2t$. At each fixed $t>0$ the same two-sided estimate holds. Up to any fixed $T$ the upper estimate is uniform. These facts follow by summing square shells of $8j$ sites.

Set $H_L(z)=G(z)-G(0)-a_L z$. By (2) and boundedness of $G'$, $H_L(R_L y)/R_L\to0$ uniformly for bounded $y$, integrating along the segment from zero and discarding a short interval near zero. The functions are uniformly Lipschitz. Gaussian tails therefore give
$$
 \mathbb E\|H_L(X_L)\|_2^2=o(R_L^2),                                               \tag{4}
$$
uniformly in the stationary case or for $0\le t\le T$.

The difference $e=h_L-X_L$ has zero mean pathwise. Testing the difference equation with $A^{-1}e$ gives
$$
 \tfrac12\partial_t\|e\|_{-1}^2
 \le-\tfrac m2\|e\|_2^2+\frac1{2m}\|H_L(X_L)\|_2^2.
$$
Thus $\mathbb E\|e\|_2^2=o(R_L^2)$ at stationarity, or in time integral over $[0,T]$ for the transient problem. At a uniformly sampled space-time point, $h_L/R_L$ is consequently tight and has vanishing probability near zero in the sense
$$
 \lim_{c\downarrow0}\limsup_{L\to\infty}\Pr(|h_L|/R_L<c)=0 .
$$
This follows by comparison with the centered Gaussian $X_L/R_L$ away from $t=0$, then discarding a short initial time interval. By (2), boundedness and truncation,
$$
 \mathbb E\int_I\!\!\int_{\mathbb T^2}|G'(h_L)-a_L|^2\,dX\,dt\longrightarrow0       \tag{5}
$$
on every fixed interval $I$ of the relevant process.

## 3. From (5) to macroscopic Gaussianity

Differentiate (1) along a deterministic shift of the white noise by $v\in L^2(dt\,dX)$. The tangent field $u$ solves
$$
 \dot u=-A P_L(G'(h_L)u)+\sigma P_Lv .
$$
These derivatives are ordinary derivatives of the integral equation under shifts of the Brownian paths at finite cutoff. In the pinned case testing with $A^{-1}u$ and integrating gives
$$
 \|u\|_{L^2(dt\,dX)}\le C\|v\|_{L^2(dt\,dX)}
$$
on any interval started with zero derivative, uniformly even as the starting time tends to $-\infty$. The forcing term is bounded by $\sigma\|v\|_2\|u\|_2/(4\pi^2)$. In the transient case the constant component is $\bar u(t)=\sigma\int_0^t\bar v(s)ds$. Testing the remaining equation costs at most $M|\bar u|\|u-\bar u\|_2$ in addition. This gives the same estimate with $C_T$.

For $F=\langle e(t),\varphi\rangle$, Duhamel's formula and this bound give
$$
 |D_v F|\le C\|v\|_{L^2}\,
 \big\|(G'(h_L)-a_L)\,A e^{-(t-s)a_L A}P_L\varphi\big\|_{L^2(s\le t,dX)}.          \tag{6}
$$
The interval begins at zero in the transient version. For the stationary version one may first start the two processes from zero at $-B$ and use exactly this inequality there. For each fixed $L$, the processes converge on fixed time intervals as $B\to\infty$ by contraction. The test factor decays exponentially into the past. Thus the variance estimate below passes to the stationary limit by dominated convergence.

The Gaussian Poincaré inequality bounds $\operatorname{Var}F$ by the expectation of the squared operator norm of $v\mapsto D_v F$. For clarity, for finitely many independent standard normals this is the Hermite expansion inequality, since a term of total degree $n\ge1$ contributes $n$ times its squared norm to gradient energy. For the Brownian input apply it to conditional expectations on growing finite sets of orthonormal noise coordinates. The directional derivatives pass under conditional expectation by the uniform bound (6), Jensen bounds the gradient energy, and the conditional expectations converge in $L^2$. This proves the needed version.

The test factor in (6) is uniformly bounded, with exponential decay for large $t-s$, so (5) gives $\operatorname{Var}F=o(1)$. Spatial translation invariance and equality of the two constant modes imply $\mathbb E F=0$. This proves (3).

For path convergence, take an individual normalized Fourier mode of eigenvalue $\lambda>0$. Its drift is $-\lambda\langle G(h_L),\varphi\rangle$. The directional derivative of this drift integrated over a time interval of length $\rho$ has norm at most $C_T\lambda\sqrt{\rho}$ by the tangent estimate. The additive noise increment costs $\sigma\sqrt{\rho}$. The mode increments are centered by translation invariance. Applying Gaussian Poincaré also to the squared centered increment gives a fourth moment bound $C_T(1+\lambda)^4\rho^2$ (truncate before applying if needed). Thus each fixed mode is tight in continuous paths.

A uniform-in-mode starting estimate follows by using the mild formula with constant diffusivity $m$. The derivative of its noise term is bounded by $C/\sqrt{\lambda}$, and the correction by $C_T\|\lambda e^{-m\lambda(t-s)}\|_{L^2(s\le t)}\le C_T\sqrt{\lambda}$. This gives a crude second moment bound $C_T(1+\lambda)$. To obtain the claimed topology use the time increment fourth moment estimate on successive dyadic partitions. The mean-square norm of the maximum increment at mesh $2^{-j}T$ is at most $C_T(1+\lambda)^2 2^{-j/2}$, so summing square roots gives
$$
 \mathbb E\sup_{0\le t\le T}|h_{L,k}(t)|^2\le C_T(1+\lambda)^2 .
$$
The same holds for $X_L$. Summing tails on the two-dimensional torus proves convergence in $C([0,T],H^{-s})$ for $s>3$. This topology already identifies every macroscopic Fourier observable and the dynamic distribution-valued limit. For a convergent subsequence of diffusivities the linear limits follow immediately by modewise convergence and the same tail bound. Different diffusivities are distinguished by the variance of any fixed nonzero mode.

## 4. Arbitrarily small analytic perturbations

Fix an integer $J\ge1$, $D>0$ and $0<\epsilon<D/2$. Define an entire real gain by $G(0)=0$ and
$$
 G'(x)=D+\epsilon (1-e^{-x^2})^J
 \sum_{j=1}^\infty \sin(\log j)
 \left[e^{-x^2/e^{2(j+1)}}-e^{-x^2/e^{2j}}\right].                              \tag{7}
$$
The series converges normally on compact complex sets by the geometric bound on the differences. On the real axis the brackets are nonnegative and sum to $1-e^{-x^2/e^2}$. Thus the global slope perturbation is at most $\epsilon$ and $G(x)=Dx+O(x^{2J+3})$. Given a finite set of complex compact seminorms the perturbation can simultaneously be made arbitrarily small by decreasing $\epsilon$.

For $r=\log|x|\to\infty$ the bracket weights concentrate within $o(r)$ of $j=r$. For instance summing over $j<r-\sqrt r$ gives a doubly exponentially small quantity by telescoping and the upper tail $j>r+\sqrt r$ is $O(e^{-2\sqrt r})$. On the central window $\sin(\log j)=\sin(\log r)+o(1)$. Therefore
$$
 G'(x)=D+\epsilon\sin(\log\log|x|)+o(1).
$$
This satisfies (2) uniformly on the required windows. As the integer $L$ grows, $\log\log\sqrt{\log L}$ is eventually increasing to infinity with successive increments tending to zero. Its sine visits every value in $[-1,1]$ subsequentially. Hence (7) has the full interval $[D-\epsilon,D+\epsilon]$ of limiting diffusivities, even when any prescribed finite initial list of nonlinear Taylor coefficients is zero. To include even terms one may add a sufficiently small entire term $x^{2J+3}e^{-x^2}$ to the derivative. It vanishes on the large-field windows and does not affect the limits.

## 5. Scope

The conclusion concerns dynamic infrared laws under diffusive scaling of (1). It supplies a sufficient class with a necessary and sufficient convergence test within it, plus an obstruction to inferring convergence to a single Gaussian diffusivity from small coefficients. It does not classify gains beyond (2). In particular growing derivatives such as the one for a cubic gain, and the possibility of a genuinely interacting fixed point for more general stable gains, remain open. No claim of convergence of a formal infinite stability matrix is needed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007832/)

L. Tiberi et al., [Gell-Mann–Low criticality in neural networks](https://arxiv.org/abs/2110.01859), on marginal flow in the balanced stochastic Wilson–Cowan model.

[Field-Theoretic Renormalization Group in Models of Growth Processes, Surface Roughening and Non-Linear Diffusion in Random Environment](https://doi.org/10.3390/sym15081556), §§2.2 and 6. This discusses the infinite family of couplings and the stability problem in a related field-theoretic model. No perturbative fixed-point equation from it is assumed here.
