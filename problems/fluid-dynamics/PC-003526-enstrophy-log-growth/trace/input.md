# PC-3526 · Manuscript before final editing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This archived input documents development. Read the [final manuscript](../submission/solution.md) for the reviewed statement, attribution, sources and scope.

## Vorticity concentration is necessary for a mean enstrophy anomaly

Fix the box and nondimensionalize. Write $g=\operatorname{curl}(a_\nu F)$, so $\|g\|_{W^{1,\infty}}\le G$ uniformly. Use normalized space integrals and define
$$
 [B]_\nu=\limsup_{T\to\infty} T^{-1}\int_1^{T+1}\!\int B(t,x)\,dx\,dt,
 \qquad H_p=[|\omega|^p]_\nu,\quad
 J(R)=[|\omega|\mathbf1_{\{|\omega|>R\}}]_\nu .
$$
Discarding the first unit avoids any initial regularity issue. The loss in the question is understood as the long-time rate for trajectories with finite initial enstrophy (or equivalently after an initial transient if starting from just finite kinetic energy). Write $\Lambda=\log(1/\nu)$ for small $\nu$.

**Result.** For every $1<p\le2$,
$$
 \chi_\nu \le C_p (1+H_p)\Lambda^{-(p-1)/2}.                     \tag{1}
$$
In particular positive limiting loss requires the mean enstrophy to grow at least as $\sqrt{\log(1/\nu)}$. Even at the $L^1$ endpoint,
$$
 \lim_{R\to\infty}\limsup_{\nu\to0} J(R)=0
 \quad\Longrightarrow\quad \chi_\nu\longrightarrow0.          \tag{2}
$$
The proof uses the stochastic scalar identity of [Drivas and Eyink](https://arxiv.org/abs/1606.00729). Its full variance includes the possibly very rough earlier vorticity. The key estimate below isolates instead the variance of the integrated **smooth forcing alone**, using long-time balance and endpoint products. No invariant measure or uniform regularity of the velocity in the viscosity limit is assumed.

### Removing the earlier vorticity from the variance

Fix $\nu$ and $h\ge1$. Sample a terminal time $t$ uniformly on $[1+h,T+1+h]$ and $x$ uniformly on the torus. For $0\le r\le h$ solve
$$
 dX_r=-u(t-r,X_r)\,dr+\sqrt{2\nu}\,dB_r,\qquad X_0=x.
$$
These maps preserve volume at fixed Brownian path by incompressibility (subtract the Brownian translation). Set
$$
 W=\omega(t,x),\quad V=\omega(t-h,X_h),\quad
 A=\int_0^h g(X_r)\,dr,\quad N=V+A-W .
$$
The vorticity equation and Itô's formula give $E(N\mid t,x)=0$ and
$$
 E N^2=2\nu E\int_0^h|\nabla\omega(t-r,X_r)|^2\,dr .
$$
Here and below take $T\to\infty$ along a subsequence realizing $\chi_\nu$ and then pass to a further subsequence to take the finitely many scalar averages used. Denote these limits again by $E$. For fixed viscosity the solutions are smooth after positive time and bounded in each fixed Sobolev norm on the time tail by standard 2D Navier–Stokes regularity for smooth time-independent forcing. Thus bounded shifts of the averaging interval have no effect. In particular $EV^2=EW^2$ and $EN^2=2h\chi_\nu$. These statements also follow by averaging the identities first, with endpoint errors vanishing at fixed $h,\nu$.

With $S=EA^2$, $D=E(A-E(A\mid t,x))^2$, expansion of $E(V+A)^2=E(W+N)^2$ and multiplication of $V+A=W+N$ by $A$ give
$$
 2h\chi_\nu=2EVA+S,\qquad S=EWA-EVA+ENA,
 \qquad |ENA|\le\sqrt{2h\chi_\nu D}.
$$
By Young's inequality these imply
$$
 h\chi_\nu+S\le C(|EVA|+|EWA|+D).                             \tag{3}
$$
For example bound $2h\chi_\nu+S$ by $2|EVA|+2S$, substitute the second identity and absorb half the first term on the left. Since $|A|\le Gh$, Hölder gives each endpoint product bounded by $H_p^{1/p}(Gh)^{1-2/p'}S^{1/p'}$, with $p'=p/(p-1)$. Alternatively truncate each endpoint at $R$. Absorbing a small multiple of $S$ gives the two bounds
$$
 \chi_\nu\le C_p H_p h^{1-p}+ C D/h,\qquad
 \chi_\nu\le C(R^2/h+J(R)+ D/h).                              \tag{4}
$$

### Dispersion controlled by vorticity

Let $Y$ be a second trajectory started at the same $(t,x)$ with independent Brownian motion. For $d$ torus distance, Lipschitz continuity and conditional variance give
$$
 D\le C h\int_0^h E d(X_r,Y_r)^2\,dr.
$$
Integral inequalities with $E$ here may equivalently be taken before the limit, using time shifts bounded by $h$ and uniform error $o_T(1)$. Lift the paths from the same point and write $Z=X-Y$ in the lift. Use $\delta=\sqrt{\nu}$ and $\Phi(Z)=\log(1+|Z|^2/\delta^2)$. Itô's formula bounds its drift above by
$$
 C + C\frac{|u(X)-u(Y)|}{\delta+|Z|},
$$
with martingale quadratic variation at most $Ch$ through time $h$. For $p>1$ the quotient is bounded by $C(M|\nabla u|(X)+M|\nabla u|(Y))$, where $M$ is the periodic Hardy–Littlewood maximal operator. This pointwise Sobolev estimate follows by telescoping averages on dyadic balls from each point to radius $d(X,Y)$ and using Poincaré on a common enlarged ball. The maximal theorem and the periodic Biot–Savart $L^p$ gradient estimate give
$$
 E\Phi(Z_r)^p\le C_p h^p(1+H_p),\qquad r\le h .
$$
Indeed, use Jensen in the drift integral, volume preservation for each marginal and the second moment for the martingale. When $d(X_r,Y_r)>\nu^{1/4}$ the logarithm is at least $\Lambda/2$. Since torus distance is bounded,
$$
 D/h\le C_p h\left(\sqrt{\nu}+h^p(1+H_p)/\Lambda^p\right).
$$
Putting $h=\sqrt\Lambda$ in (4) proves (1).

For (2), split vorticity into $|\omega|\le K$ and its complement, applying the periodic Biot–Savart operator to each part. The first contribution to the expected drift is bounded by $CK$ using the preceding $p=2$ argument. For the second use the periodic kernel $B$ with $|B(z)|\le C/d(z,0)$ and $|\nabla B(z)|\le C/d(z,0)^2$ by the logarithmic Green function. For $a=d(X,z)$, $b=d(Y,z)$,
$$
 \frac{|B(X-z)-B(Y-z)|}{\delta+|Z|}
 \le C\left(\frac1{a(\delta+a)}+\frac1{b(\delta+b)}\right).
$$
If the separation is at most half the smaller radius use the derivative bound on the shortest segment. Otherwise use the size bound and the smaller radius. Each right-hand kernel has integral $O(1+\Lambda)$. Fubini and the uniform marginals now give
$$
 E\Phi(Z_r)\le C h(1+K+(1+\Lambda)J(K)).
$$
Consequently for fixed $h,K$,
$$
 \limsup_{\nu\to0}D/h\le C h^2 \limsup_{\nu\to0}J(K).
$$
Send $K\to\infty$ first. In the second estimate of (4) next let $h\to\infty$ with $R$ fixed and finally $R\to\infty$. This proves (2).

The kinetic energy hypothesis of the problem alone does not supply the tail condition or a sufficiently slow growth bound in (1). The existence of a fixed profile exhibiting an anomaly remains open here.
