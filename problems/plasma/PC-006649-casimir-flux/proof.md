# Higher Casimir flux in a slow-heating Vlasov–Kraichnan limit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Statement

There is a nonzero constant-flux range for **both** rough and smooth forcing in a precise quasi-steady limit of the model in PC-6649. In particular the passive-scalar suggestion in Appendix A of the source is not a general obstruction for the specified relative Casimirs. The order of the heating, observation and collision limits matters. I prove a time-averaged result, using phase-space coarse graining of the full distribution before taking the Casimir.

Take a circle of fixed length $L$, and no spatially constant electric mode. Write $D_0=D(0)$ and assume $0<c\le D_0\le C$. For the rough case take a truncated Fourier series with positive weights proportional to $j^{-1-\alpha}$, $1\le j\le N$, $0<\alpha<2$, and $N^{-\alpha}\le C\nu$, so the small-scale cutoff recedes. In the smooth case take fixed positive weights through a finite cutoff, including wavenumber one, for instance $j^{-3}$. We also allow any fixed smooth covariance with $D_0-D(x)\asymp\operatorname{dist}(x,L\mathbb Z)^2$. Denote the limiting value of $D_0$ by $D_*>0$.

Let $p=2n\ge4$, $g(f)=f^p$. Take a nonnegative nonconstant Schwartz function $F_0$ on the velocity line. Use homogeneous deterministic initial data
$$
f(0,v)=A F_0(v/R),\quad T=\nu^{-1/2},\quad R=T,\quad A=R^{1/p}.
$$
The amplitude fixes injection units. With any other $A>0$ divide all fluxes by $A^p/R$, by linearity. The physical separation is $1\ll T\ll R^2/D_0$.

For smooth nonnegative unit-mass product mollifiers of widths $\ell_x,\ell_v$, periodically continued in space, let $\Pi_\ell$ be the transfer defined below. For any fixed $0<a<b<\infty$,
$$
\frac{1}{(b-a)T}\int_{aT}^{bT}\Pi_\ell(t)\,dt
\longrightarrow D_*\int_{\mathbb R}g''(F_0)|F_0'|^2\,dv>0
$$
uniformly for **all** $0<\ell_x\le L$ and $\nu^{1/8}\le\ell_v\le1$. In particular both widths may shrink by a common scale factor over a growing range. The unfiltered collisional loss has the same averaged limit. The result concerns a family of slow-heating data. No stationary forcing outside the given equation is introduced.

## Exact budget

In the formulas below brackets denote integration in $dx\,dv/L$ and expectation. Write the electric noise as $\sum_j\sigma_j(x)\,dW_j$ with $\sum_j\sigma_j(x)\sigma_j(x')=2D(x-x')$. Stratonovich conversion adds $D_0\partial_{vv}f$ and the homogeneous mean $F$ solves $F_t=D_0 F_{vv}$. Use a bar for convolution, $u=\bar f$, $U=\bar F$, $J=\overline{vf}-vu$, $Z_j=\overline{\sigma_j f_v}$. Then
$$
\begin{aligned}
\frac{d}{dt}\langle g(u)-g(U)\rangle&=I_\ell-\Pi_\ell-C_\ell,\\
I_\ell&=D_0\langle g''(U)U_v^2\rangle,\\
\Pi_\ell&=\left\langle g''(u)\left(D_0u_v^2-\tfrac12\sum_j Z_j^2-u_x J\right)\right\rangle,\\
C_\ell&=\nu\langle g''(u)u_v(u-U)_v\rangle.
\end{aligned}
$$
Indeed the filtered streaming term is $v u_x+\partial_x J$, and Itô's formula supplies $\sum Z_j^2/2$. These identities follow by integration by parts with the periodic and decaying boundaries. At zero filter width the transfer vanishes. Subtracting the displayed equation from the full balance places $+\Pi_\ell$ in the unresolved budget, with source $I_0-I_\ell$. The relative Casimir includes all the cross terms with the mean. The signed collision term need not be nonnegative at every resolution.

## Decorrelation estimate

The main step is
$$
\langle |f(t)-F(t)|^2\rangle=o(A^2 T/R)\qquad (t=aT,\ a>0\text{ fixed}).
\tag{1}
$$
First omit the deterministic forcing $-\nu F_{vv}$, retaining $\nu f_{vv}$, and call the result $h$. The error in mean-square norm is at most $\nu\int_0^t\|F_{vv}\|_2\,ds=O(\nu t A/R^{3/2})$ by the contractive homogeneous propagator. This contraction follows from the energy identity or averaging volume-preserving transport with independent molecular velocity noise. Similarly $\|f\|_\infty\le C A$ for $0\le t\le bT$ by the maximum principle with that deterministic source.

The second moment of $h$ is given by two replicas with the same electric field and independent molecular noises. To check the representation, apply Itô to $h(x,v)h(x',v')$ and average. The generator has streaming $-v\partial_x-v'\partial_{x'}$, diffusion $(D_0+\nu)(\partial_{vv}+\partial_{v'v'})$ and cross term $2D(x-x')\partial_v\partial_{v'}$. Its diffusion representation starts both particles at $(x,v)$ when computing $\mathbb E h(x,v)^2$. The difference in positions $X$ and the negative velocity difference $V$ satisfy
$$
dX=V\,dt,\qquad dV=\sqrt{q(X)}\,dB_t,\quad q(x)=4(D_0-D(x)+\nu),\qquad X_0=V_0=0.
$$
Each individual velocity increment $Y_i$ is centered Gaussian with variance $2(D_0+\nu)t$. The joint increment law is independent of the starting common velocity because its covariance depends only on $X$, and common velocity cancels from $dX$.

Put $C_F(z)=\int F_0(y)F_0(y+z)\,dy$. Integration over $v$ now gives
$$
\langle h^2\rangle=A^2R\,\mathbb E C_F(V_t/R).
$$
For $(\mathbb Eh)^2$ the same formula holds with independent replicas, thus with variance $4(D_0+\nu)t$ in the argument before division by $R^2$. Since $C_F$ is smooth even with bounded fourth derivative and $\mathbb EV_t^4=O(t^2)$, (1) follows if
$$
\mathbb E V_t^2=4(D_0+\nu)t+o(T).
\tag{2}
$$
In fact the Taylor remainder costs $O(A^2t^2/R^3)$ and passage from $h$ to $f$ uses the preceding norm bound and contraction of centering.

## Proof of (2) by a random clock

Lift positions to the real line, put $H(x)=\int_0^x q(y)\,dy$, and $P=H(L)=4L(D_0+\nu)$. In the clock $s=\int_0^t q(X_r)\,dr$, velocity becomes a standard Brownian motion $B_s$ and $H(X)$ becomes $Y_s=\int_0^s B_u\,du$. Consequently physical time is
$$
\tau(s)=\int_0^s h_\nu(Y_r)\,dr,\qquad h_\nu(y)=1/q(H^{-1}(y)).
$$
Here $h_\nu$ is $P$-periodic with average $L/P$. This change follows also by starting with Brownian motion and inverting the strictly increasing clock. For fixed $\nu>0$ both clocks are nonsingular.

For $\gamma=\alpha$ in the rough case and $\gamma=2$ in the smooth case,
$$
q(x)\asymp \nu+\operatorname{dist}(x,L\mathbb Z)^\gamma.
$$
For the rough Fourier series, upper-bound each $1-\cos(2\pi jx/L)$ by a constant times $\min(j^2x^2,1)$ near zero. The untruncated lower bound follows from $j$ of order $1/|x|$ in a fixed subinterval where the cosine is bounded away from one. Away from zero the first mode suffices. The missing tail is $O(N^{-\alpha})=O(\nu)$, absorbed using the positive molecular floor. Integrating this comparison on either side of a period endpoint gives
$$
h_\nu(y)\le C\min\{\nu^{-1},\operatorname{dist}(y,P\mathbb Z)^{-\beta}\},
\qquad \beta=\gamma/(1+\gamma)\le2/3.
$$
For example near zero use $H(x)\lesssim x(\nu+x^\gamma)$, hence $H(x)^\beta\lesssim\nu+x^\gamma$.

Since $Y_r$ is a centered Gaussian of variance $r^3/3$, for $0<r\le1$ its wrapped density has supremum $O(r^{-3/2})$. Splitting at distance $r^{3/2}$ from a period endpoint gives
$\mathbb Eh_\nu(Y_r)\lesssim\min(\nu^{-1},r^{-3\beta/2})$.
Thus the first unit of clock time contributes $O(1+|\log\nu|)=o(T)$ in expectation, even in the borderline smooth case. In the rough case the bound is $O(1)$.

For every fixed $c>0$,
$$
\tau(cT)/T-cL/P\to0\quad\text{in probability}.
$$
Here are details to handle the varying singular weight. For $r\ge1$ the wrapped density is bounded uniformly. Truncating $h_\nu$ at level $M$ therefore costs $o_M(1)$ after normalization, uniformly in $\nu$, by the integrable power bound. For distinct fixed positive $u,v$, the pair $(Y_{Tu},Y_{Tv})$ has covariance $T^3$ times a positive definite matrix by Brownian scaling. Its wrapped density converges uniformly to the uniform product density, by summing the Gaussian Fourier coefficients on the period square whose side $P$ stays bounded above and away from zero. The same holds for one marginal. The normalized integral with truncated weight thus converges in mean square to $c$ times its period average by dominated convergence on $(u,v)\in[0,c]^2$. Removing the truncation proves the claim.

By monotonicity the inverse $s(aT)/T$ converges in probability to $4D_*a$. It is uniformly bounded because $q$ is bounded. The martingale isometry gives $\mathbb E V_{aT}^2=\mathbb E s(aT)$, proving (2).

## Finishing the budget

At either time endpoint the relative filtered Casimir is nonnegative and at most $CA^{p-2}\langle|f-F|^2\rangle=o(A^p T/R)$ by Taylor expansion, centering and convolution. This proves the required small storage change without assuming a closure. For all intermediate times the same second moment is $O(A^2T/R)$ by the replica estimate with $\mathbb E V_t^2=O(t)$. Young's inequality gives $\|(u-U)_v\|_2\lesssim\ell_v^{-1}A\sqrt{T/R}$ in the space and ensemble norm, and $\|U_v\|_2\lesssim A/\sqrt R$. Consequently
$$
|C_\ell|\lesssim(A^p/R)\nu(1+T/\ell_v^2)=o(A^p/R)
$$
uniformly on the stated range. Rescaling the heat solution by $R$ shows that $I_\ell/(A^p/R)$ converges uniformly to the displayed positive constant, since $T/R^2\to0$ and $\ell_v/R\to0$. This proves the plateau. Using (1) without filtering in the exact full balance proves the matching collisional loss.

For comparison, at a fixed smooth cutoff and fixed observation time with fixed data, $q(x)\le C(x^2+\nu)$ implies $\mathbb E(X_t^2+V_t^2)=O_t(\nu)$ by Gronwall. The autocorrelation formula then gives vanishing full quadratic loss. For every even $p$ the same conclusion follows by bounding the convexity defect of molecular averaging of the transported bounded initial datum by a constant times its variance, and treating the deterministic source as above (its $L^1$ norm integrated in time is $O_t(\nu)$). Thus the slow-heating limit is substantive. This argument does not give an instantaneous flux law, a universal limit for other orders of cutoffs, or a plateau for the different observable $\langle(f-F)^p\rangle$.
