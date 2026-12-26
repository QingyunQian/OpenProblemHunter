# An all-time concentration reduction for random oscillator phases

Fix the mesh, write $M=K^2$ and use natural logarithms. For this ensemble the scale for **strong** confinement diverges. I obtain a probability sandwich uniform even over infinitely many returns, independent of assumptions on the classical behavior of the Bohmian flow.

Let $\mu$ be the Born probability at zero, $p$ the product ground density and $p_j$ its transport through $j$ periods. For cell $C$ let $u_j(C)=p_j(C)/\mu(C)$, and put
\[
 A_j(a)=\sum_{u_j(C)>K^a}p_j(C),\qquad
 R_K=\liminf_{j\to\infty}\int_0^1 A_j(a)\,da.
\]
The events in the sum occupy Born mass at most $K^{-a}$. For fixed $0<r<1$, $0<\eta<1$, and any $0<b<1/4$, for all sufficiently large $K$
\[
 \Pr(R_K\ge r+\eta)-O(K^{-b\eta/3})\ \le\ p_M(r)\
 \le\Pr(R_K\ge r-\eta)+O(K^{-b\eta/3}).
\]
Also $\bar H(0)=\log K+O_{L^1}(1)$, and in fact
\[
 \bar H(0)=\log\frac{\pi^2 K}{2\epsilon^2}
          +\sum_C p(C)\log p(C)+o_{L^1}(1).
\]
For example strong confinement forces a positive transported mass in cells of vanishing total Born probability at every sufficiently late return, except on a polynomially small set of phases. It is not enough simply to find nonmixing islands.

## Uniform logarithmic estimates

Write $S_K(x)=\sum_{m<K}|\phi_m(x)|^2$. The diagonal Mehler formula
\[
 \sum_{m\ge0} z^m|\phi_m(x)|^2=
 \frac{\exp[-(1-z)x^2/(1+z)]}{\sqrt{\pi(1-z^2)}}
\]
gives $S_K(x)\le C\sqrt K$ at $z=e^{-1/K}$. For a lower bound use $z=e^{-A/K}$ for fixed large $A$, subtracting the tail bounded by $e^{-A/2}$ times the full series at $\sqrt z$. For $x^2\le K/2$ the ratio of that tail bound to the original series is at most $\sqrt2 e^{-A/2+A/4}$ since the exponent coefficient is at most $A/(2K)$. For $x^2>K/2$ the ground term alone suffices to give the global bound $c\sqrt K e^{-2x^2}$ in what follows. On the inner region the argument in fact gives $c\sqrt K$. At each fixed $x$, $S_K(x)/\sqrt K\to\sqrt2/\pi$ by the nonnegative-coefficient power-series Tauberian theorem applied to the displayed formula (singularity exponent $1/2$).

The random field has pointwise mean intensity $m(q)=S_K(q_1)S_K(q_2)/K^2$. At any fixed point normalize the amplitude by $\sqrt m$. It becomes a sum $Z$ of independent uniform phasors with squared coefficients summing to one. Uniformly in the coefficients,
$\Pr(|Z|\le t)\le C t^{1/2}$ for $0<t<1$.
Indeed the real projection has characteristic function $\prod J_0(|c_i|s)$. The bound $|J_0(s)|\le(1+c s^2)^{-1/4}$ for some $c>0$ follows from its expansion at zero, strict modulus below one elsewhere and the large-argument $O(s^{-1/2})$ bound. Hence the product is bounded by $(1+c s^2)^{-1/4}$. Majorize the interval indicator by $\exp(1/2-X^2/(2t^2))$ and integrate its Fourier transform to get the estimate. In particular $\mathbb E|Z|^{-2b}$ is bounded for $b<1/4$.

Define
\[
 Y=\int p(q)\,[\log(p(q)/(K|\psi(q)|^2))]_+\,dq .
\]
The global Mehler lower bound implies $p/(Km)\le C e^{|q|^2}$. Jensen in probability measure $p\,dq$ and the negative moment bound give $\mathbb E e^{bY}\le C_b$. On the other side, with $H_0=\bar H(0)$,
\[
 \log K-H_0=\sum_C p(C)\log[K\mu(C)/p(C)].
\]
Jensen and $\mathbb E\mu(C)\le C\epsilon^2/K$ give $\mathbb E\exp(\log K-H_0)\le C_\epsilon$ by using the exponential of the weighted sum with the factors $1/p(C)$ separated as the finite constant $\exp[-\sum p(C)\log p(C)]$.

For the sharper constant, the matrix of multiplication by the cell indicator compressed to the $K^2$ modes satisfies $0\le B\le I$. Random phase pairing gives $\mathrm{Var}(\mu(C))\le\operatorname{tr}B^2/K^4\le\mathbb E\mu(C)/K^2$. Thus $K\mu(C)$ converges in mean square for each fixed cell to $2\epsilon^2/\pi^2$. Its log positive part has a uniform exponential moment. For the negative part apply Jensen on each cell with normalized area measure to $(K|\psi|^2)^{-b}$, which bounds the negative log in mean by $C_b+2\sup_C |q|^2$ (constant may depend on mesh). This also gives uniform integrability for fixed cells. The bound is summable with Gaussian weights $p(C)$, proving the claimed constant.

## No exchange of the time and size limits

The stroboscopic map preserves $\mu$ by equivariance and periodicity. The transported density ratio is a rearrangement of $p/|\psi|^2$ almost everywhere. Cell averaging is conditional expectation, so convexity of $u[\log(u/K)]_+$ gives a bound $Y$ on the excess positive entropy above the truncation at $\log K$, simultaneously for all periods. The negative part has magnitude at most $1/e$ by $u\log u\ge-1/e$. Integrating the threshold indicators now gives
\[
 -1/e\le\bar H(2\pi j)-\log K\int_0^1 A_j(a)da\le Y .
\]
Also $H_0\le\log K+Y$. Outside probability $O(K^{-b\eta/3})$, both $Y$ and $\log K-H_0$ are at most $\eta\log K/3$. Taking the liminf proves the sandwich. Since $A_j$ decreases, one can replace the integral by upper and lower sums on $m$ uniform thresholds with deterministic difference at most $1/m$. In particular for $a<r-\eta$, confinement requires $\liminf_j A_j(a)\ge(r-\eta-a)/(1-a)$ on that event.

This puts the random-phase normalization and the high-density tails under control, complementing [the original runs](https://arxiv.org/abs/1310.1899) and [later simulations](https://arxiv.org/abs/2205.13701). The remaining unknown is dynamical, namely the probability of the sustained concentration events. No finite-time extrapolation or sign of the limiting confinement probability is assumed.
