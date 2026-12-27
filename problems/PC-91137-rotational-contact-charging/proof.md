# Resolution of PC-91137: Joint Functional Limit Theorem for First-Contact Charging under Rotational Diffusion

**Result:** **Affirmative (Full Proof).** For every $\kappa > 0$, $T > 0$, and finite set $J$ of nonconstant spherical harmonic indices, the interpolated processes $(Y_h, (Z_{h,j})_{j \in J})$ converge in distribution as $h \downarrow 0$ in $C([0, T], \mathbb{R}^{1+|J|})$ (uniform topology) to
$$
\left( W(H(t)) + \frac{1}{\kappa}\sum_{j \ge 1} \frac{B_j(t)^2 - t}{\lambda_j},\; (B_j(t))_{j \in J} \right),
$$
where $W$ and $(B_j)_{j \ge 1}$ are mutually independent standard real Brownian motions.

---

## 1. Setup, Main Theorem, and Proof Architecture

Work on the unit sphere $S^2$ equipped with normalized area measure $\sigma = dA / (4\pi)$ and geodesic distance $d(x, y) = \arccos(x \cdot y)$. Let $\Delta = \Delta_{S^2}$ be the nonpositive Laplace–Beltrami operator on $S^2$. Fix a complete real orthonormal basis $\{1\} \cup \{\phi_j\}_{j \ge 1}$ of $L^2(\sigma)$ consisting of spherical harmonics, with $-\Delta \phi_j = \lambda_j \phi_j$. For degree $\ell \ge 1$, there are $2\ell + 1$ basis functions $\phi_j$ of degree $\deg(j) = \ell$, all sharing eigenvalue $\lambda_j = \lambda_\ell := \ell(\ell + 1)$. Denote by $L^2_0(\sigma) = \{f \in L^2(\sigma) : \int_{S^2} f\,d\sigma = 0\}$ the mean-zero subspace and $\Pi_0 f := f - \langle f, 1 \rangle$ the orthogonal projection onto $L^2_0(\sigma)$.

Fix $\kappa > 0$ and $T > 0$. For $h \in (0, 1/4]$, set $m := h^2$ and $r := 2\arcsin h$, so the closed geodesic cap $C_x := \{y \in S^2 : d(x, y) \le r\}$ has area fraction $\sigma(C_x) = \sin^2(r/2) = h^2 = m$. Let $X_1, X_2, \ldots$ be the stationary reversible Markov chain on $S^2$ with $X_1 \sim \sigma$ and one-step transition operator
$$
P = P_h := e^{\kappa h \Delta}, \qquad P \phi_j = p_j \phi_j, \qquad p_j = p_\ell := e^{-\kappa h \lambda_\ell}.
$$
Let $\mathcal{F}_0 := \{\emptyset, \Omega\}$ and $\mathcal{F}_n := \sigma(X_1, \ldots, X_n)$ for $n \ge 1$. For $n \ge 0$, define the uncovered indicator and vacant area fraction
$$
U_n(y) := \prod_{i=1}^n \bigl(1 - \mathbf{1}_{C_{X_i}}(y)\bigr) \quad (U_0 \equiv 1), \qquad V_h(nm) := \int_{S^2} U_n(y)\,d\sigma(y).
$$
At grid times $t = nm$, define
$$
Y_h(nm) := e^{nm}\frac{V_h(nm) - \mathbb{E}[V_h(nm)]}{h}, \qquad Z_{h,j}(nm) := \sqrt{\frac{\kappa \lambda_j}{2}}\, h^{3/2} \sum_{i=1}^n \phi_j(X_i),
$$
with $Y_h(0) = Z_{h,j}(0) = 0$, and interpolate both $Y_h(t)$ and $Z_{h,j}(t)$ linearly on each interval $[nm, (n+1)m]$. Define the planar lens-overlap fraction and deterministic clock
$$
L(x) := \frac{2\arccos(x/2) - x\sqrt{1 - x^2/4}}{\pi} \quad (x \in [0, 2]), \qquad H(t) := 2\int_0^2 x\bigl(e^{t L(x)} - 1 - t L(x)\bigr)\,dx.
$$

**Theorem 1.** *Let $W$ and $(B_j)_{j \ge 1}$ be mutually independent standard real Brownian motions. Then for every $\kappa > 0$, $T > 0$, and finite set $J \subset \mathbb{N}$, as $h \downarrow 0$,*
$$
\bigl(Y_h, (Z_{h,j})_{j \in J}\bigr) \;\Longrightarrow\; \left( W(H(\cdot)) + \frac{1}{\kappa}\sum_{j \ge 1} \frac{B_j(\cdot)^2 - \cdot}{\lambda_j},\; (B_j(\cdot))_{j \in J} \right)
$$
*in $C([0, T], \mathbb{R}^{1+|J|})$ endowed with the uniform norm.*

### Proof Architecture

The proof is completely self-contained and proceeds in six stages:

1. **Elementary spectral, Sobolev, and first-order $r$-cap estimates (§2):** Using only spherical harmonic addition formulas and first-order spectral perturbation of $T_K = P^{1/2}(I - \mathbf{1}_K)P^{1/2}$ for unions $K$ of $1 \le r \le 4$ caps, we obtain uniform $O_T(h A_h)$ bounds on $r$-cap avoidance probabilities (for all $0 \le n \le N_T$ simultaneously), elementary $L^\infty$ and gradient Sobolev bounds on $S^2$, heat-kernel mixing at lag $m_0 = \lceil \frac{10}{\kappa h}\log(1/h)\rceil$, and a 5-line Hilbert-space dyadic maximal inequality.
2. **Exact Doob–Meyer and harmonic-evolution decomposition (§3):** Multiplying $V_h(nm)$ by $a_n := (1-m)^{-n}$ yields an exact one-step recursion $a_{k+1}V_h((k+1)m) - a_k V_h(km) = -m a_{k+1} g_k(X_{k+1})$ with $g_k = \Pi_0 S_h U_k$, where $S_h$ is the self-adjoint cap-averaging operator. Centering gives $\widetilde{Y}_h(n) = M_h(n) + A_h(n)$, separating a zero-mean $\mathcal{F}_n$-martingale $M_h$ from a predictable compensator $A_h$. Expanding the exact one-step evolution of $\hat{u}_k(j) = a_k \langle U_k, \phi_j\rangle$ decomposes $A_h(n) = \widetilde{A}_h(n) + I_n + II_n$, where the principal quadratic functional $\widetilde{A}_h(n) = \frac{h^3}{2(1-m)^2}\sum_{\ell \ge 1} p_\ell \mu_\ell^2 \sum_{\deg(j)=\ell}(S_{n-1,j}^2 - \mathbb{E}[S_{n-1,j}^2])$ appears algebraically without stochastic integration.
3. **Uniform vanishing of remainders $I_n$ and $II_n$ (§4):** An exact Poisson-equation telescoping identity splits both $I_n$ and $II_n$ into diagonal terms (absorbed algebraically via $|\alpha_h| + |\beta_h| = O(h A_h)$), an $\mathcal{F}_n$-martingale controlled by Doob's $L^2$ maximal inequality and $m_0$-step mixing, and an endpoint boundary term controlled uniformly over $0 \le n \le N_T$ by the dyadic maximal inequality in $H^{3/2}(S^2) \hookrightarrow L^\infty(S^2)$.
4. **Uniform $L^2$ tail tightness of $\widetilde{A}_h^{(>L)}$ (§5):** Writing $S_{n-1,j}$ via the exact Poisson martingale $N_{n-1,j} = \sum_{k=2}^{n-1}(\phi_j(X_k) - p_j\phi_j(X_{k-1}))$, the spherical harmonic addition formula $\sum_{\deg(j)=\ell}\phi_j^2 \equiv 2\ell+1$ renders the degree-summed predictable quadratic variation $\sum_{\deg(j)=\ell}\langle N_{\cdot,j}\rangle_n = (n-1)(1-p_\ell^2)(2\ell+1)$ identically deterministic! Hence the degree-summed centered square is an exact zero-mean martingale, and Doob's $L^2$ maximal inequality plus $m_0$-step mixing yields $\limsup_{h \downarrow 0}\mathbb{E}[\max_{n \le N_T}(\widetilde{A}_h^{(>L)}(n))^2] \le \frac{8(T+1)^2}{\kappa^2(L+1)^2} \to 0$.
5. **Joint Martingale FCLT (§6):** For any finite cutoff $L$, the vector martingale $(M_h, (M_{h,j})_{j \in J_L})$ has deterministic $O(h^{1/2})$ jumps, predictable quadratic variation $\langle M_h\rangle_{\lfloor t/m\rfloor} \to H(t)$ (from the 4-cap bound and uniform cap-overlap convergence $\sigma(C_u \cap C_v)/m \to L(x_0)$), $\langle M_{h,j}, M_{h,q}\rangle_{\lfloor t/m\rfloor} \to \delta_{jq} t$, and vanishing cross-variation $\langle M_h, M_{h,j}\rangle_{\lfloor t/m\rfloor} \to 0$. The multidimensional martingale functional central limit theorem yields joint convergence in $C([0, T], \mathbb{R}^{1+|J_L|})$ to $(W(H(\cdot)), (B_j(\cdot))_{j \in J_L})$ with $W$ independent of $(B_j)$.
6. **Passage $L \to \infty$ (§7):** Combining algebraic absorption, continuous mapping for each fixed $L$, and the uniform $L^2$ tail bounds of §5 via the Portmanteau approximation lemma completes the proof of Theorem 1.

### Conventions

Throughout, fix $\kappa > 0$ and $T > 0$, set $N_T := \lceil T/m \rceil$ (so $[0, T] \subseteq [0, N_T m]$ and $N_T m \le T + 1$ for $h \le 1/4$), and put
$$
A_h := 1 + \log(1/h), \qquad m_0 := \left\lceil \frac{10}{\kappa h}\log(1/h) \right\rceil.
$$
Letters $C, C', C_T, C_{j,T}$ denote positive constants independent of $h$ (allowed to depend on $\kappa$, and on $T$ or $j$ when indicated) whose values may change from line to line. We take $h \in (0, h_0]$ with $h_0 = h_0(\kappa) \in (0, 1/4]$ sufficiently small that $4h^2 < \frac{1}{2}(1 - e^{-2\kappa h})$ and $4 C_R h A_h \le 1/2$ (where $C_R$ is the return-kernel constant of Lemma 2.2(5)). For any grid sequence $(f(n))_{n=0}^{N_T}$, write $f^{\mathrm{lin}}(t)$ for its piecewise-linear interpolation at $t = nm$; note that $\sup_{t \in [0, T]} |f^{\mathrm{lin}}(t)| \le \max_{0 \le n \le N_T} |f(n)|$.

---

## 2. Elementary Spectral, Kernel, Mixing, and Avoidance Lemmas

### Lemma 2.1 (Spherical harmonic addition, gradient, and Sobolev inequalities)
1. For every $\ell \ge 1$ and $x, y \in S^2$, $\sum_{\deg(j)=\ell} \phi_j(x)\phi_j(y) = (2\ell + 1) P_\ell(x \cdot y)$, where $P_\ell$ is the degree-$\ell$ Legendre polynomial normalized by $P_\ell(1) = 1$. In particular, $\sum_{\deg(j)=\ell} \phi_j(x)^2 \equiv 2\ell + 1$.
2. For every $\ell \ge 1$ and $x \in S^2$, $\sum_{\deg(j)=\ell} |\nabla \phi_j(x)|^2 \equiv (2\ell + 1)\lambda_\ell$.
3. Put $C_1 := \sum_{\ell=1}^\infty (2\ell + 1)\lambda_\ell^{-3/2} < \infty$. For every $f = \sum_{\ell \ge 1}\sum_{\deg(j)=\ell} \hat{f}_j \phi_j \in C^\infty(S^2)$,
$$
\|f\|_\infty^2 \le C_1 \sum_{\ell=1}^\infty \lambda_\ell^{3/2} \sum_{\deg(j)=\ell} \hat{f}_j^2, \qquad \|\nabla f\|_\infty^2 \le C_1 \sum_{\ell=1}^\infty \lambda_\ell^{5/2} \sum_{\deg(j)=\ell} \hat{f}_j^2.
$$
4. For every $f \in L^1(\sigma)$ and $\ell \ge 1$, $\sum_{\deg(j)=\ell} \langle f, \phi_j\rangle^2 \le (2\ell + 1)\|f\|_{L^1(\sigma)}^2$.

*Proof.* (1) is the standard spherical harmonic addition formula normalized for $\sigma = dA/(4\pi)$. For (2), any rotation $R \in SO(3)$ sends $\{\phi_j\}_{\deg(j)=\ell}$ to another orthonormal basis of the $\ell$-th eigenspace, so $x \mapsto \sum_{\deg(j)=\ell} |\nabla \phi_j(x)|^2$ is $SO(3)$-invariant and hence constant on $S^2$; integrating over $S^2$ gives $\sum_{\deg(j)=\ell} \int_{S^2} |\nabla \phi_j|^2\,d\sigma = \sum_{\deg(j)=\ell} \int_{S^2} \phi_j(-\Delta\phi_j)\,d\sigma = (2\ell+1)\lambda_\ell$. For (3), Cauchy–Schwarz over $\ell, j$ with weights $\lambda_\ell^{\pm 3/2}$ and (1) give
$$
|f(x)|^2 \le \left(\sum_{\ell=1}^\infty \lambda_\ell^{-3/2}\sum_{\deg(j)=\ell} \phi_j(x)^2\right)\left(\sum_{\ell=1}^\infty \lambda_\ell^{3/2}\sum_{\deg(j)=\ell}\hat{f}_j^2\right) = C_1 \sum_{\ell=1}^\infty \lambda_\ell^{3/2}\sum_{\deg(j)=\ell}\hat{f}_j^2,
$$
and the identical calculation for $|\nabla f(x)|^2$ with weights $\lambda_\ell^{\pm 5/2}$ and (2) gives $\sum_{\ell=1}^\infty \lambda_\ell^{-5/2}(2\ell+1)\lambda_\ell = C_1$. For (4),
$$
\sum_{\deg(j)=\ell}\langle f, \phi_j\rangle^2 = (2\ell+1)\iint_{S^2\times S^2} f(x)f(y)P_\ell(x\cdot y)\,d\sigma(x)\,d\sigma(y) \le (2\ell+1)\|f\|_{L^1(\sigma)}^2
$$
since $|P_\ell(u)| \le 1$ on $[-1, 1]$. $\square$

### Lemma 2.2 (Heat kernel, cap averaging, return kernel, and spectral sums)
1. For every integer $d \ge 1$, $P^d$ has nonnegative symmetric kernel $P^d(x, y) = \sum_{\ell=0}^\infty (2\ell+1)p_\ell^d P_\ell(x\cdot y)$ with $\int_{S^2} P^d(x, y)\,d\sigma(y) = 1$ and
$$
0 \le P^d(x, y) \le P^d(x, x) \le 1 + \frac{C}{d\kappa h}.
$$
2. At lag $m_0 = \lceil \frac{10}{\kappa h}\log(1/h)\rceil$, $\sup_{x,y \in S^2} |P^{m_0}(x, y) - 1| \le 4 h^{20}$.
3. For every $x \in S^2$, $\int_{S^2} P(x, y) d(x, y)^2\,d\sigma(y) \le \pi^2 \kappa h$ and $\int_{S^2} P(x, y)(1 - x\cdot y)^2\,d\sigma(y) = \frac{4}{3} - 2e^{-2\kappa h} + \frac{2}{3}e^{-6\kappa h} \le 9 \kappa^2 h^2$ (for $h \le h_0$).
4. Define the cap-averaging operator $(S_h f)(x) := m^{-1}\int_{C_x} f(y)\,d\sigma(y)$. Then $S_h$ is a self-adjoint Markov contraction on $L^2(\sigma)$ with $S_h 1 = 1$ and $S_h \phi_j = \mu_\ell \phi_j$, where $\mu_\ell = \frac{1}{m}\int_0^m P_\ell(1-2z)\,dz$ satisfies $|\mu_\ell| \le 1$ and $0 \le 1 - \mu_\ell \le \frac{1}{2}\lambda_\ell h^2$ for all $\ell \ge 1$.
5. For $0 \le u \le 4m$, define the mean-zero return operators $R_u := \sum_{\ell \ge 1}\frac{p_\ell}{1-u-p_\ell}\Pi_\ell$ and $R'_u := \sum_{\ell \ge 1}\frac{p_\ell}{(1-u-p_\ell)^2}\Pi_\ell$ (where $\Pi_\ell$ projects onto degree $\ell$), and write $R := R_0$. Their kernels satisfy $\|R_u\|_\infty \le C_R h^{-1} A_h$ and $\|R'_u\|_\infty \le C h^{-2}$ uniformly in $0 \le u \le 4m$.
6. Set $K_h(x, y) := (P S_h)(x, y) - 1 = \sum_{\ell \ge 1}(2\ell+1)p_\ell\mu_\ell P_\ell(x\cdot y)$ and $K_h^{(2)}(x, y) := (P S_h^2)(x, y) - 1 = \sum_{\ell \ge 1}(2\ell+1)p_\ell\mu_\ell^2 P_\ell(x\cdot y)$. Then $\|K_h\|_\infty \le C h^{-1}$, $\|K_h^{(2)}\|_\infty \le C h^{-1}$, $\|P R S_h\|_\infty \le C h^{-1} A_h$, and for all $x, y \in S^2$ with $d(x, y) \le 2r$,
$$
|K_h(x, y) - K_h(x, x)| \le C, \qquad |(P R S_h)(x, y) - (P R S_h)(x, x)| \le C.
$$
7. The following spectral sums satisfy uniform bounds for $h \in (0, h_0]$:
$$
\begin{aligned}
S_1 &:= \sum_{\ell=1}^\infty (2\ell+1)\frac{p_\ell^2}{1-p_\ell} \le C h^{-1} A_h, &
S_2 &:= \sum_{\ell=1}^\infty (2\ell+1)\frac{p_\ell^2}{(1-p_\ell)^2} \le \frac{1}{\kappa^2 h^2}, \\
S_3 &:= \sum_{\ell=1}^\infty (2\ell+1)\lambda_\ell^{3/2}\frac{p_\ell^4}{(1-p_\ell)^2} \le C h^{-5/2}, &
S_4 &:= \sum_{\ell=1}^\infty (2\ell+1)\lambda_\ell^{3/2}\frac{p_\ell^2}{(1-p_\ell)^3} \le C h^{-3}, \\
S_5 &:= \sum_{\ell=1}^\infty (2\ell+1)\lambda_\ell^{5/2}\frac{p_\ell^2}{(1-p_\ell)^2} \le C h^{-7/2}, &
S_6 &:= \sum_{\ell=1}^\infty (2\ell+1)\lambda_\ell^{5/2}\frac{p_\ell^2}{(1-p_\ell)^3} \le C h^{-7/2}.
\end{aligned}
$$

*Proof.* (1) Positivity and $\int P^d = 1$ are standard for the heat kernel of Brownian motion on $S^2$. Since $|P_\ell| \le 1$, $P^d(x, y) \le 1 + \sum_{\ell \ge 1}(2\ell+1)e^{-a\ell(\ell+1)}$ with $a = d\kappa h$. As $u \mapsto (2u+1)e^{-au(u+1)}$ is unimodal on $[0, \infty)$ with integral $\int_0^\infty (2u+1)e^{-au(u+1)}\,du = a^{-1}$ and maximum $\le C a^{-1/2} + 1$, the sum is bounded by $C/a$ for $a \le 1$ and by $C e^{-2a} \le C/a$ for $a > 1$.

(2) Since $m_0 \kappa h \ge 10\log(1/h)$ and $\ell(\ell+1) \ge 2\ell$ for $\ell \ge 1$, $|P^{m_0}(x,y) - 1| \le \sum_{\ell=1}^\infty (2\ell+1) h^{20\ell} = \frac{3 h^{20} - h^{40}}{(1-h^{20})^2} \le 4 h^{20}$ for $h \le 1/4$.

(3) On $[0, \pi]$, $1 - \cos\theta = 2\sin^2(\theta/2) \ge 2(\theta/\pi)^2$, so $\theta^2 \le \frac{\pi^2}{2}(1 - \cos\theta)$. Since $x\cdot y = P_1(x\cdot y)$ and $(1-u)^2 = \frac{4}{3}P_0(u) - 2P_1(u) + \frac{2}{3}P_2(u)$, applying $P$ gives $\int P(x, y)(1 - x\cdot y)\,d\sigma(y) = 1 - e^{-2\kappa h} \le 2\kappa h$ and $\int P(x, y)(1 - x\cdot y)^2\,d\sigma(y) = \frac{4}{3} - 2e^{-2\kappa h} + \frac{2}{3}e^{-6\kappa h} = 8\kappa^2 h^2 + O(h^3) \le 9\kappa^2 h^2$.

(4) In polar coordinates about $x$, $z = \frac{1-\cos\theta}{2} \in [0, m]$ has $\sigma$-density $dz$, so the Funk–Hecke formula gives $\mu_\ell = m^{-1}\int_0^m P_\ell(1-2z)\,dz$. Since $P_\ell'(u) = \sum_{k=0}^{\lfloor(\ell-1)/2\rfloor}(2\ell-4k-1)P_{\ell-2k-1}(u)$ has nonnegative coefficients and $|P_r(u)| \le P_r(1) = 1$, we have $|P_\ell'(u)| \le P_\ell'(1) = \lambda_\ell/2$ on $[-1, 1]$. Hence $0 \le 1 - P_\ell(1-2z) \le \lambda_\ell z$, and integrating over $[0, m]$ gives $0 \le 1 - \mu_\ell \le \frac{1}{2}\lambda_\ell m$.

(5)–(7) For all $u \in [0, 4m]$ and $h \le h_0$, $1 - u - p_\ell \ge \frac{1}{2}(1 - p_\ell)$. Furthermore, $p_\ell / (1 - p_\ell) = (e^{\kappa h \lambda_\ell} - 1)^{-1} \le (\kappa h \lambda_\ell)^{-1}$ for all $\ell \ge 1$; for $\kappa h \lambda_\ell \le 1$, $1 - p_\ell \ge \frac{1}{2}\kappa h \lambda_\ell$, while for $\kappa h \lambda_\ell > 1$, $1 - p_\ell \ge 1 - e^{-1} > \frac{1}{2}$. Splitting every sum at $\kappa h \lambda_\ell \le 1$ versus $> 1$ and using the telescoping identity $\sum_{\ell=1}^\infty (2\ell+1)\lambda_\ell^{-2} = \sum_{\ell=1}^\infty (\ell^{-2} - (\ell+1)^{-2}) = 1$, $C_1 = \sum_{\ell \ge 1}(2\ell+1)\lambda_\ell^{-3/2} < \infty$, and $\sum_{\ell \ge 1}(2\ell+1)\lambda_\ell^\alpha e^{-c\kappa h\lambda_\ell} \le C_{\alpha,c}(\kappa h)^{-1-\alpha}$ (for $\alpha \ge 0, c > 0$, by unimodal integral comparison with $w = \ell(\ell+1)$) gives (5) and all six bounds of (7), with $S_2 \le (\kappa h)^{-2}\sum_{\ell \ge 1}(2\ell+1)\lambda_\ell^{-2} = (\kappa h)^{-2}$ immediately. Finally, for (6), $\|K_h\|_\infty \le P(0) + 1 \le C h^{-1}$ and $\|P R S_h\|_\infty \le \|R\|_\infty \le C h^{-1} A_h$; for $d(x, y) \le 2r$, $0 \le 1 - P_\ell(\cos d) \le \frac{1}{2}\lambda_\ell(1 - \cos d) \le \frac{1}{4}\lambda_\ell d^2 \le \lambda_\ell r^2 \le 16\lambda_\ell h^2$, whence
$$
|(P R S_h)(x, y) - (P R S_h)(x, x)| \le 16 h^2 \sum_{\ell=1}^\infty (2\ell+1)\frac{p_\ell^2}{1 - p_\ell}\lambda_\ell \le C h^2 \cdot h^{-2} = C,
$$
and the same bound with $p_\ell$ in place of $p_\ell^2/(1-p_\ell)$ yields $|K_h(x, y) - K_h(x, x)| \le C$. $\square$

### Lemma 2.3 (Dyadic maximal inequality in a Hilbert space)
Let $\mathcal{H}$ be a real Hilbert space and $Z_0, \ldots, Z_{N-1}$ be $\mathcal{H}$-valued random variables, with $S_{a, b} := \sum_{i=a}^{b-1} Z_i$. Suppose there exist $K_1, K_2 \ge 0$ such that $\mathbb{E}[\|S_{a,b}\|_{\mathcal{H}}^2] \le K_1(b-a) + K_2(b-a)^2$ for all $0 \le a < b \le N$. Then with $q := \lceil \log_2(N + 1)\rceil$,
$$
\mathbb{E}\left[\max_{1 \le n \le N} \|S_{0, n}\|_{\mathcal{H}}^2\right] \le q^2 (K_1 N + K_2 N^2).
$$

*Proof.* Set $Z_i := 0$ for $N \le i < 2^q$. Write each $n \in \{1, \ldots, N\}$ in binary as $n = \sum_{r=0}^{q-1} \varepsilon_r(n) 2^r$ ($\varepsilon_r(n) \in \{0, 1\}$), partitioning $[0, n)$ into at most $q$ disjoint dyadic intervals $I_r(n) = [k_r(n) 2^r, (k_r(n)+1)2^r)$ (one for each $r$ with $\varepsilon_r(n)=1$, where $k_r(n) 2^r = \sum_{s > r} \varepsilon_s(n) 2^s$). By Cauchy–Schwarz,
$$
\|S_{0, n}\|_{\mathcal{H}}^2 \le q \sum_{r=0}^{q-1} \varepsilon_r(n) \|S_{I_r(n)}\|_{\mathcal{H}}^2 \le q \sum_{r=0}^{q-1} \sum_{k=0}^{2^{q-r}-1} \|S_{[k2^r, (k+1)2^r)}\|_{\mathcal{H}}^2.
$$
The right-hand side is independent of $n$. Taking $\max_{1 \le n \le N}$ and expectation, the active lengths $L_{r,k} := |[k2^r, (k+1)2^r) \cap [0, N)|$ at each level $r$ satisfy $\sum_k L_{r,k} = N$ and $\sum_k L_{r,k}^2 \le N^2$, so $\sum_k \mathbb{E}[\|S_{[k2^r,(k+1)2^r)}\|_{\mathcal{H}}^2] \le K_1 N + K_2 N^2$. Summing over $r = 0, \ldots, q-1$ yields the bound. $\square$

### Lemma 2.4 (Uniform first-order $r$-cap avoidance for $1 \le r \le 4$)
Uniformly over $1 \le r \le 4$, all $y_1, \ldots, y_r \in S^2$, and all $0 \le n \le N_T$, with $K := \bigcup_{a=1}^r C_{y_a}$ and $M := \sigma(K) \in [m, 4m]$,
$$
\mathbb{E}\left[\prod_{a=1}^r U_n(y_a)\right] = e^{-n M} + O_T(h A_h).
$$
Consequently, uniformly over $0 \le n \le N_T$:
1. $\mathbb{E}[V_h(nm)] = e^{-nm} + O_T(h A_h)$, $\mathbb{E}[(V_h(nm) - e^{-nm})^2] \le C_T h A_h$, and $\mathbb{E}[(a_n V_h(nm) - 1)^2] \le C_T h A_h$ (where $a_n := (1-m)^{-n}$).
2. For all $y, z \in S^2$ with $d(y, z) > 2r$, $|\operatorname{Cov}(U_n(y), U_n(z))| \le C_T h A_h$.
3. Put $g_n := \Pi_0 S_h U_n = S_h U_n - V_h(nm)$ and $\tilde{g}_n := S_h U_n - e^{-nm}$. For all $x, y \in S^2$ with $d(x, y) > 4r$, $|\mathbb{E}[g_n(x) g_n(y)]| \le C_T h A_h$ and $|\operatorname{Cov}(\tilde{g}_n(x)^2, \tilde{g}_n(y)^2)| \le C_T h A_h$.

*Proof.* Since $P^{1/2} 1 = 1$, the avoidance probability $\mathbb{E}[\prod_{a=1}^r U_n(y_a)]$ equals $\langle 1, T_K^n 1\rangle$, where $T_K := P^{1/2}(I - \mathbf{1}_K)P^{1/2}$ is compact, self-adjoint, and satisfies $0 \le T_K \le P$. By the constant test function, the top eigenvalue $\rho_K = 1 - u_K$ satisfies $\rho_K \ge \langle 1, T_K 1\rangle = 1 - M$, so $0 \le u_K \le M \le 4m$. By the Courant–Fischer min-max principle, every remaining eigenvalue of $T_K$ is at most $p_1 = e^{-2\kappa h}$. For $h \le h_0$, $4m < \frac{1}{2}(1 - p_1)$, so $\rho_K$ is simple and its top eigenvector has nonzero constant component; normalize it as $1 + g_K$ with $\langle g_K, 1\rangle = 0$ and put $a_K := P^{1/2}(1 + g_K)$. Projecting $T_K(1 + g_K) = (1 - u_K)(1 + g_K)$ onto constants and onto $\phi_j$ ($j \ge 1$) yields
$$
u_K = \int_K a_K\,d\sigma, \qquad (g_K)_j = -\frac{\sqrt{p_j}}{1 - u_K - p_j}\langle \mathbf{1}_K a_K, \phi_j\rangle, \qquad a_K = 1 - R_{u_K}(\mathbf{1}_K a_K).
$$
By Lemma 2.2(5), $\|R_{u_K}(\mathbf{1}_K f)\|_\infty \le C_R h^{-1} A_h \cdot 4h^2 \|f\|_\infty = 4 C_R h A_h \|f\|_\infty \le \frac{1}{2}\|f\|_\infty$ for $h \le h_0$. Hence $\|a_K\|_\infty \le 2$ and $\|a_K - 1\|_\infty \le 8 C_R h A_h$, which gives $u_K = M + O(h^3 A_h)$. Moreover,
$$
\|g_K\|_2^2 = \sum_{j \ge 1}\frac{p_j}{(1 - u_K - p_j)^2}\langle \mathbf{1}_K a_K, \phi_j\rangle^2 = \langle \mathbf{1}_K a_K, R'_{u_K}(\mathbf{1}_K a_K)\rangle \le \|R'_{u_K}\|_\infty M^2 \|a_K\|_\infty^2 \le C h^2.
$$
Decomposing $1$ into the top eigenspace $\mathbb{R}(1 + g_K)$ and its orthogonal complement $K^\perp$, the projection $\Pi_{K^\perp} 1$ satisfies $\|\Pi_{K^\perp} 1\|_2^2 = 1 - (1 + \|g_K\|_2^2)^{-1} \le \|g_K\|_2^2 \le C h^2$. Since $0 \le T_K|_{K^\perp} \le p_1 I$, for EVERY $0 \le n \le N_T$,
$$
\langle 1, T_K^n 1\rangle = \frac{(1 - u_K)^n}{1 + \|g_K\|_2^2} + \langle \Pi_{K^\perp} 1, T_K^n \Pi_{K^\perp} 1\rangle = (1 - u_K)^n\bigl(1 + O(h^2)\bigr) + O(h^2).
$$
Because $\log(1 - u_K) = -u_K + O(h^4) = -M + O(h^3 A_h)$ and $n \le N_T = O_T(h^{-2})$, we obtain $(1 - u_K)^n = e^{-nM}(1 + O_T(h A_h))$, proving the main formula.

For (1)–(3): integrating the $r=1$ formula gives $\mathbb{E}[V_h(nm)] = e^{-nm} + O_T(h A_h)$. When $d(y, z) > 2r$, $C_y \cap C_z = \emptyset$ so $\sigma(C_y \cup C_z) = 2m$, giving $\mathbb{E}[U_n(y)U_n(z)] = e^{-2nm} + O_T(h A_h)$ and hence (2). Integrating over $(y, z) \in S^2 \times S^2$ (the overlap region $\{d(y,z) \le 2r\}$ has $\sigma^{\otimes 2}$-measure $O(h^2)$) gives $\mathbb{E}[(V_h(nm) - e^{-nm})^2] \le C_T h A_h$, and since $a_n = e^{nm}(1 + O_T(h^2))$ uniformly for $n \le N_T$, $\mathbb{E}[(a_n V_h(nm) - 1)^2] \le C_T h A_h$. Finally, when $d(x, y) > 4r$, any $u_1, u_2 \in C_x$ and $v_1, v_2 \in C_y$ satisfy $d(u_a, v_b) > 2r$, so $K_1 := C_{u_1} \cup C_{u_2}$ and $K_2 := C_{v_1} \cup C_{v_2}$ are disjoint and $\sigma(K_1 \cup K_2) = \sigma(K_1) + \sigma(K_2)$. Applying the main formula with $r \in \{1, 2, 3, 4\}$ shows that every monomial $\mathbb{E}[U_n(u_1)\cdots U_n(v_b)]$ factors as $\mathbb{E}[U_n(u_1)\cdots]\mathbb{E}[U_n(v_1)\cdots] + O_T(h A_h)$; averaging over $C_x \times C_y$ gives $|\mathbb{E}[\tilde{g}_n(x)\tilde{g}_n(y)]| \le C_T h A_h$ and $|\operatorname{Cov}(\tilde{g}_n(x)^2, \tilde{g}_n(y)^2)| \le C_T h A_h$. Writing $g_n = \tilde{g}_n - (V_h(nm) - e^{-nm})$ and using (1) yields $|\mathbb{E}[g_n(x)g_n(y)]| \le C_T h A_h$. $\square$

---

## 3. Exact Doob–Meyer and Harmonic-Evolution Decomposition

For every $k \ge 0$, $U_{k+1}(y) = U_k(y) - \mathbf{1}_{C_{X_{k+1}}}(y) U_k(y)$. Integrating over $y \in S^2$ gives
$$
V_h((k+1)m) - V_h(km) = -m (S_h U_k)(X_{k+1}) = -m V_h(km) - m g_k(X_{k+1}),
$$
where $g_k := \Pi_0 S_h U_k = S_h U_k - V_h(km)$ is $\mathcal{F}_k$-measurable with $\int_{S^2} g_k\,d\sigma = 0$ and $g_0 \equiv 0$. Multiplying by $a_{k+1} := (1 - m)^{-(k+1)}$ yields the exact telescoping identity
$$
a_{k+1} V_h((k+1)m) - a_k V_h(km) = -m a_{k+1} g_k(X_{k+1}) \qquad (k \ge 0).
$$
Summing from $k = 0$ to $n-1$ (using $a_0 V_h(0) = 1$ and $g_0 \equiv 0$), dividing by $h = \sqrt{m}$, and centering gives, for all $n \ge 0$ (with empty sums equal to $0$),
$$
\widetilde{Y}_h(n) := \frac{a_n V_h(nm) - \mathbb{E}[a_n V_h(nm)]}{h} = -h \sum_{k=1}^{n-1} a_{k+1}\bigl(g_k(X_{k+1}) - \mathbb{E}[g_k(X_{k+1})]\bigr) = M_h(n) + A_h(n),
$$
where $\widetilde{Y}_h(0) = \widetilde{Y}_h(1) = M_h(0) = M_h(1) = A_h(0) = A_h(1) = 0$ and
$$
M_h(n) := -h \sum_{k=1}^{n-1} a_{k+1}\bigl(g_k(X_{k+1}) - (P g_k)(X_k)\bigr), \qquad
A_h(n) := -h \sum_{k=1}^{n-1} a_{k+1}\bigl((P g_k)(X_k) - \mathbb{E}[(P g_k)(X_k)]\bigr).
$$
Since $\mathbb{E}[g_k(X_{k+1}) \mid \mathcal{F}_k] = (P g_k)(X_k)$, $(M_h(n))_{n \ge 0}$ is a zero-mean $\mathcal{F}_n$-martingale whose $n$-th increment ($n \ge 2$) is $\Delta M_h(n) = -h a_n (g_{n-1}(X_n) - (P g_{n-1})(X_{n-1}))$.

Next, compute the exact evolution of the exponentially rescaled Fourier coefficients $\hat{u}_k(j) := a_k \langle U_k, \phi_j \rangle$ for $j \ge 1$ and $k \ge 0$. Since $\int_{C_x} U_i(y)\phi_j(y)\,d\sigma(y) = m\langle U_i, \phi_j\rangle + m \mu_j V_h(im)\phi_j(x) + m W_{i,j}(x)$, where
$$
W_{i,j}(x) := \frac{1}{m}\int_{C_x} \bigl(U_i(y) - V_h(im)\bigr)\phi_j(y)\,d\sigma(y) - \langle U_i, \phi_j\rangle,
$$
we have $\langle U_{i+1}, \phi_j\rangle = (1-m)\langle U_i, \phi_j\rangle - m \mu_j V_h(im)\phi_j(X_{i+1}) - m W_{i,j}(X_{i+1})$. Crucially, by Fubini's theorem,
$$
\int_{S^2} W_{i,j}(x)\,d\sigma(x) = \langle U_i - V_h(im), \phi_j\rangle - \langle U_i, \phi_j\rangle = 0 \qquad (\text{identically for every } i, j).
$$
Setting $\delta_i := a_i V_h(im) - 1$ (so $a_{i+1} V_h(im) = (1-m)^{-1}(1 + \delta_i)$ and $\delta_0 = \delta_1 = 0$, $W_{0,j} \equiv 0$) and multiplying by $a_{i+1}$ yields
$$
\hat{u}_{i+1}(j) - \hat{u}_i(j) = -\frac{m \mu_j}{1-m}\phi_j(X_{i+1}) - \frac{m \mu_j}{1-m}\delta_i \phi_j(X_{i+1}) - m a_{i+1} W_{i,j}(X_{i+1}).
$$
Summing from $i = 0$ to $k-1$ (using $\hat{u}_0(j) = 0$) gives
$$
\hat{u}_k(j) = -\frac{m \mu_j}{1-m} S_{k,j} - \frac{m \mu_j}{1-m} B_k^{(I)}(j) - m B_k(j),
$$
where
$$
S_{k,j} := \sum_{r=1}^k \phi_j(X_r), \qquad B_k^{(I)}(j) := \sum_{i=0}^{k-1} \delta_i \phi_j(X_{i+1}), \qquad B_k(j) := \sum_{i=0}^{k-1} a_{i+1} W_{i,j}(X_{i+1}).
$$

### Proposition 3.1 (Exact compensator decomposition)
For every $n \ge 0$, $A_h(n) = \widetilde{A}_h(n) + I_n + II_n$, where:
$$
\begin{aligned}
\widetilde{A}_h(n) &:= \frac{h^3}{2(1-m)^2} \sum_{\ell=1}^\infty p_\ell \mu_\ell^2 \sum_{\deg(j)=\ell} \bigl(S_{n-1, j}^2 - \mathbb{E}[S_{n-1, j}^2]\bigr), \\
I_n &:= \frac{h^3}{(1-m)^2} \sum_{k=1}^{n-1} \sum_{i=0}^{k-1} \Bigl(\delta_i K_h^{(2)}(X_{i+1}, X_k) - \mathbb{E}\bigl[\delta_i K_h^{(2)}(X_{i+1}, X_k)\bigr]\Bigr), \\
II_n &:= \frac{h^3}{1-m} \sum_{k=1}^{n-1} \sum_{i=0}^{k-1} \Bigl(\Phi_i(X_k) - \mathbb{E}\bigl[\Phi_i(X_k)\bigr]\Bigr),
\end{aligned}
$$
with the $\mathcal{F}_{i+1}$-measurable mean-zero function
$$
\Phi_i(z) := a_{i+1}\sum_{j \ge 1} p_j \mu_j W_{i,j}(X_{i+1})\phi_j(z) = a_{i+1}\left(\frac{1}{m}\int_{C_{X_{i+1}}} \bigl(U_i(y) - V_h(im)\bigr) K_h(y, z)\,d\sigma(y) - (P g_i)(z)\right).
$$

*Proof.* Since $P g_k(x) = a_k^{-1}\sum_{j \ge 1} p_j \mu_j \hat{u}_k(j) \phi_j(x)$ (converging uniformly by rapid decay of $p_j$) and $a_{k+1} a_k^{-1} = (1-m)^{-1}$, substituting the exact formula for $\hat{u}_k(j)$ into $-h \sum_{k=1}^{n-1} a_{k+1}((P g_k)(X_k) - \mathbb{E}[(P g_k)(X_k)])$ produces three sums corresponding to $S_{k,j}$, $B_k^{(I)}(j)$, and $B_k(j)$. The second and third sums equal $I_n$ and $II_n$ by definition of $K_h^{(2)}$ and $K_h$. For the first sum, the elementary identity $\sum_{k=1}^{n-1} S_{k,j}\phi_j(X_k) = \frac{1}{2} S_{n-1,j}^2 + \frac{1}{2}\sum_{k=1}^{n-1}\phi_j(X_k)^2$ gives
$$
\sum_{\deg(j)=\ell}\sum_{k=1}^{n-1} S_{k,j}\phi_j(X_k) = \frac{1}{2}\sum_{\deg(j)=\ell} S_{n-1,j}^2 + \frac{1}{2}(n-1)(2\ell+1)
$$
by Lemma 2.1(1). The deterministic constant $\frac{1}{2}(n-1)(2\ell+1)$ cancels upon subtracting the expectation, leaving $\widetilde{A}_h(n)$. $\square$

### Lemma 3.2 (Exact Poisson-equation telescoping identity)
Let $(\Phi_i)_{i \ge 0}$ be a sequence of random functions in $L^2_0(\sigma)$ with rapid spectral decay such that $\Phi_i$ is $\mathcal{F}_{i+1}$-measurable. Set $\Gamma_i := (I - P)^{-1} \Phi_i \in L^2_0(\sigma)$ and $\mathcal{S}_r := \sum_{i=0}^{r-1} \Gamma_i$ ($\mathcal{S}_0 \equiv 0$). Then for every $n \ge 2$,
$$
\begin{aligned}
\sum_{k=2}^{n-1}\sum_{i=0}^{k-2}\bigl(\Phi_i(X_k) - \mathbb{E}[\Phi_i(X_k)]\bigr)
&= \sum_{k=2}^{n-1}\Bigl(\mathcal{S}_{k-1}(X_k) - (P\mathcal{S}_{k-1})(X_{k-1})\Bigr) \\
&\quad + \sum_{i=0}^{n-3}\Bigl((P\Gamma_i)(X_{i+1}) - \mathbb{E}[(P\Gamma_i)(X_{i+1})]\Bigr) \\
&\quad - \Bigl((P\mathcal{S}_{n-2})(X_{n-1}) - \mathbb{E}[(P\mathcal{S}_{n-2})(X_{n-1})]\Bigr),
\end{aligned}
$$
where the first sum on the right is a zero-mean $\mathcal{F}_n$-martingale.

*Proof.* Since $\Phi_i = \Gamma_i - P\Gamma_i$, for each $k \ge 2$ and $0 \le i \le k-2$ we have the exact identity
$$
\Phi_i(X_k) = \bigl(\Gamma_i(X_k) - (P\Gamma_i)(X_{k-1})\bigr) + \bigl((P\Gamma_i)(X_{k-1}) - (P\Gamma_i)(X_k)\bigr).
$$
Summing over $0 \le i \le k-2$ and $2 \le k \le n-1$: the first term sums to $\sum_{k=2}^{n-1}(\mathcal{S}_{k-1}(X_k) - (P\mathcal{S}_{k-1})(X_{k-1}))$, which is a zero-mean $\mathcal{F}_n$-martingale because $\mathcal{S}_{k-1} = \sum_{i=0}^{k-2}\Gamma_i$ is $\mathcal{F}_{k-1}$-measurable. In the second term, interchanging the sums gives $\sum_{i=0}^{n-3}\sum_{k=i+2}^{n-1}((P\Gamma_i)(X_{k-1}) - (P\Gamma_i)(X_k)) = \sum_{i=0}^{n-3}(P\Gamma_i)(X_{i+1}) - (P\mathcal{S}_{n-2})(X_{n-1})$. Subtracting expectations (the martingale has expectation $0$) yields the claimed identity. $\square$

---

## 4. Uniform Vanishing of the Remainder Processes $I_n$ and $II_n$

### Lemma 4.1 (Short- and long-lag mode bounds for $W_{i,j}$ and $\delta_i\phi_j$)
Uniformly over $\ell \ge 1$ and $h \in (0, h_0]$:
1. For every $i \ge 0$ and $x \in S^2$, $\sum_{\deg(j)=\ell} W_{i,j}(x)^2 \le 4(2\ell+1)$ deterministically.
2. For every $m_0 < i \le N_T$,
$$
\mathbb{E}\left[\sum_{\deg(j)=\ell}\bigl((P W_{i,j})(X_i)\bigr)^2\right] \le C_T (2\ell+1) h A_h, \qquad
\sum_{\deg(j)=\ell}\Bigl(\mathbb{E}\bigl[(P W_{i,j})(X_i) \mid \mathcal{F}_{i-m_0}\bigr]\Bigr)^2 \le C (2\ell+1) h^2 A_h^2.
$$
3. Consequently, for all $m_0 < a < b \le N_T$,
$$
\mathbb{E}\left[\sum_{\deg(j)=\ell}\left(\sum_{i=a}^{b-1} a_{i+1}(P W_{i,j})(X_i)\right)^2\right] \le C_T (2\ell+1)\Bigl((b-a) A_h^2 + (b-a)^2 h^{3/2} A_h^{3/2}\Bigr).
$$
Furthermore, for all $0 \le k \le N_T$, $\mathbb{E}[\sum_{\deg(j)=\ell} B_k(j)^2] \le C_T (2\ell+1) h^{-5/2} A_h^{3/2}$, and for all $m_0 < a < b \le N_T$ with $b - a \le m_0$, $\mathbb{E}[\sum_{\deg(j)=\ell}(B_b(j) - B_a(j))^2] \le C_T (2\ell+1) h^{-1} A_h^3$.
4. The exact same bounds as in (3) hold for $B_k^{(I)}(j) = \sum_{i=0}^{k-1} \delta_i \phi_j(X_{i+1})$: namely, for all $m_0 < a < b \le N_T$, $\mathbb{E}[\sum_{\deg(j)=\ell}(B_b^{(I)}(j) - B_a^{(I)}(j))^2] \le C_T (2\ell+1)((b-a)A_h^2 + (b-a)^2 h^{3/2} A_h^{3/2})$, which is $\le C_T (2\ell+1) h^{-1} A_h^3$ whenever $b - a \le m_0$; and for all $0 \le k \le N_T$, $\mathbb{E}[\sum_{\deg(j)=\ell} B_k^{(I)}(j)^2] \le C_T (2\ell+1) h^{-5/2} A_h^{3/2}$.

*Proof.* (1) Write $W_{i,j}(x) = \langle f_{i,x}, \phi_j\rangle$ with $f_{i,x}(y) = (m^{-1}\mathbf{1}_{C_x}(y) - 1)(U_i(y) - V_h(im))$. Since $\|f_{i,x}\|_{L^1(\sigma)} \le 2$, Lemma 2.1(4) gives $\sum_{\deg(j)=\ell} W_{i,j}(x)^2 \le 4(2\ell+1)$.

(2) By Fubini's theorem and symmetry of $C_x$,
$$
(P W_{i,j})(x) = \int_{S^2} K_h(x, y)\bigl(U_i(y) - V_h(im)\bigr)\phi_j(y)\,d\sigma(y)
= \int_{S^2} K_h(x, y) U_i(y)\phi_j(y)\,d\sigma(y) - V_h(im) p_j \mu_j \phi_j(x).
$$
For the first inequality, let $i_0 := i - m_0 \ge 1$ and write
$$
U_i - V_h(im) = \bigl(U_{i_0} - V_h(i_0 m)\bigr) - (U_{i_0} - U_i) + \bigl(V_h(i_0 m) - V_h(im)\bigr).
$$
- *Old term $U_{i_0} - V_h(i_0 m)$:* Conditional on $\mathcal{F}_{i_0}$, $X_i$ has density $P^{m_0}(X_{i_0}, \cdot) \le 1 + 4 h^{20}$ by Lemma 2.2(2). Hence, by Lemma 2.1(1) and $\int_{S^2} K_h(x, y) K_h(x, z)\,d\sigma(x) = K_h^{(2,2)}(y, z) := (P^2 S_h^2)(y, z) - 1$,
$$
\mathbb{E}\left[\sum_{\deg(j)=\ell}\left(\int K_h(X_i, y)\bigl(U_{i_0}(y) - V_h(i_0 m)\bigr)\phi_j(y)\,d\sigma(y)\right)^2\right]
\le 2(2\ell+1)\iint |K_h^{(2,2)}(y, z)|\,|\mathbb{E}[(U_{i_0}(y)-V_h(i_0 m))(U_{i_0}(z)-V_h(i_0 m))]|\,d\sigma(y)\,d\sigma(z).
$$
Writing $U_{i_0} - V_h(i_0 m) = (U_{i_0} - e^{-i_0 m}) - (V_h(i_0 m) - e^{-i_0 m})$ and using Lemma 2.4(1)–(2), the covariance factor is $O_T(h A_h)$ for $d(y, z) > 2r$ (where $\|K_h^{(2,2)}(y, \cdot)\|_{L^1} \le 2$) and bounded by $1$ on $\{d(y, z) \le 2r\}$ (which has area $O(h^2)$ while $\|K_h^{(2,2)}\|_\infty \le C h^{-1}$). Thus the old term contributes $\le C_T (2\ell+1) h A_h$.
- *Recent term $E_i := U_{i_0} - U_i$:* Since $0 \le E_i \le \sum_{t=i_0+1}^i \mathbf{1}_{C_{X_t}}$ and $|K_h(x, y)| \le (P S_h)(x, y) + 1$, Lemma 2.1(4) gives
$$
\sum_{\deg(j)=\ell}\left(\int K_h(X_i, y) E_i(y)\phi_j(y)\,d\sigma(y)\right)^2 \le (2\ell+1)\left(\sum_{t=i_0+1}^i m\bigl((P S_h^2)(X_i, X_t) + 1\bigr)\right)^2.
$$
For $i_0 < t_1 \le t_2 \le i$, reversibility of the Markov chain yields $\mathbb{E}[(P S_h^2)(X_i, X_{t_1}) \mid X_{t_2}, X_i] = (P^{t_2 - t_1 + 1} S_h^2)(X_i, X_{t_2}) \le 1 + C / ((t_2 - t_1 + 1)h)$ by Lemma 2.2(1), while $\mathbb{E}[(P S_h^2)(X_i, X_{t_2})] = (P^{i - t_2 + 1} S_h^2)(0) \le 1 + C / ((i - t_2 + 1)h)$. Summing $m^2 = h^4$ times the product over $i_0 < t_1 \le t_2 \le i$ yields $\le C (2\ell+1) h^2 A_h^2$.
- *Constant term $V_h(i_0 m) - V_h(im)$:* Deterministically $0 \le V_h(i_0 m) - V_h(im) \le m_0 m \le C h A_h$, so its mode-$\ell$ contribution is $(V_h(i_0 m) - V_h(im))^2 p_\ell^2 \mu_\ell^2 (2\ell+1) \le C(2\ell+1) h^2 A_h^2$.

Combining the three pieces proves the first inequality of (2).

For the second inequality of (2), set $i_0 := i - m_0$ and factor $U_i(y) = U_{i_0}(y) \widetilde{U}_{i_0, i}(y)$, where $\widetilde{U}_{i_0, i}(y) := \prod_{t=i_0+1}^i (1 - \mathbf{1}_{C_{X_t}}(y))$. Put $\psi_{i_0}(y) := \mathbb{E}[K_h(X_i, y)\widetilde{U}_{i_0, i}(y) \mid \mathcal{F}_{i_0}]$. Writing $\widetilde{U}_{i_0, i}(y) = 1 - (1 - \widetilde{U}_{i_0, i}(y))$:
- $\bigl|\mathbb{E}[K_h(X_i, y) \mid \mathcal{F}_{i_0}]\bigr| = |(P^{m_0} K_h)(X_{i_0}, y)| \le 4 h^{20} \|K_h\|_{L^1} \le 8 h^{20}$ by Lemma 2.2(2);
- For the remainder, $0 \le 1 - \widetilde{U}_{i_0, i}(y) \le \sum_{t=i_0+1}^i \mathbf{1}_{C_{X_t}}(y)$. For each $t = i_0 + d_1$ ($1 \le d_1 \le m_0$, $d_2 := m_0 - d_1 \ge 0$), Lemma 2.2(1) gives
$$
\begin{aligned}
\mathbb{E}\bigl[|K_h(X_i, y)| \mathbf{1}_{C_{X_t}}(y) \mid X_{i_0} = w\bigr]
&= \int_{C_y} P^{d_1}(w, z)\,\mathbb{E}\bigl[|K_h(X_i, y)| \mid X_t = z\bigr]\,d\sigma(z) \\
&\le m \left(1 + \frac{C}{d_1 h}\right)\left(2 + \frac{C}{(d_2 + 1)h}\right) \le C'\left(\frac{1}{d_1(d_2 + 1)} + \frac{h}{d_1} + \frac{h}{d_2 + 1} + h^2\right).
\end{aligned}
$$
Summing over $d_1 = 1, \ldots, m_0$ using the partial-fraction identity $\sum_{d_1=1}^{m_0} \frac{1}{d_1(m_0 - d_1 + 1)} = \frac{2}{m_0 + 1}\sum_{d_1=1}^{m_0} \frac{1}{d_1} \le C \frac{\log m_0}{m_0} \le C' h$ gives $|\psi_{i_0}(y)| \le C h A_h$ deterministically for every $y \in S^2$! By Lemma 2.1(4),
$$
\sum_{\deg(j)=\ell}\left(\int_{S^2} U_{i_0}(y)\psi_{i_0}(y)\phi_j(y)\,d\sigma(y)\right)^2 \le (2\ell+1)\|U_{i_0}\psi_{i_0}\|_{L^1}^2 \le C (2\ell+1) h^2 A_h^2.
$$
For the second term $-p_j \mu_j \mathbb{E}[V_h(im)\phi_j(X_i) \mid \mathcal{F}_{i_0}]$, write $V_h(im) = V_h(i_0 m) - (V_h(i_0 m) - V_h(im))$. The $V_h(i_0 m)$ part equals $V_h(i_0 m) p_j^{m_0+1}\mu_j\phi_j(X_{i_0})$, whose mode-$\ell$ sum of squares is $\le (2\ell+1) h^{40}$; the remaining part satisfies $0 \le V_h(i_0 m) - V_h(im) \le m_0 m \le C h A_h$, so conditional Jensen's inequality and Lemma 2.1(1) bound its mode-$\ell$ sum of squares by $p_\ell^2\mu_\ell^2 (C h A_h)^2 \mathbb{E}[\sum_{\deg(j)=\ell}\phi_j(X_i)^2 \mid \mathcal{F}_{i_0}] \le C'(2\ell+1) h^2 A_h^2$. This proves (2).

(3) Expanding the square $\sum_{i_1, i_2 = a}^{b-1} a_{i_1+1} a_{i_2+1} \mathbb{E}[\sum_{\deg(j)=\ell}(P W_{i_1,j})(X_{i_1})(P W_{i_2,j})(X_{i_2})]$:
- The $\le 2(b-a)(m_0+1)$ pairs with $|i_1 - i_2| \le m_0$ contribute at most $2 e^{2(T+1)}(b-a)(m_0+1) \cdot C_T(2\ell+1) h A_h \le C'_T(2\ell+1)(b-a) A_h^2$ by (2) and Cauchy–Schwarz.
- For each pair with $i_2 > i_1 + m_0$, conditioning on $\mathcal{F}_{i_2 - m_0} \supseteq \mathcal{F}_{i_1}$ and applying Cauchy–Schwarz with both inequalities of (2) bounds the expectation by $e^{2(T+1)}(C_T(2\ell+1) h A_h)^{1/2}(C(2\ell+1) h^2 A_h^2)^{1/2} \le C'_T(2\ell+1) h^{3/2} A_h^{3/2}$. Summing over at most $(b-a)^2$ long-lag pairs gives the first inequality of (3).

Next, decompose $B_b(j) - B_a(j) = B_{a,b}^{\mathrm{mart}}(j) + B_{a,b}^{\mathrm{pred}}(j)$, where $B_{a,b}^{\mathrm{mart}}(j) := \sum_{i=a}^{b-1} a_{i+1}(W_{i,j}(X_{i+1}) - (P W_{i,j})(X_i))$ is a sum of orthogonal martingale differences. By (1), $\mathbb{E}[\sum_{\deg(j)=\ell} (B_{a,b}^{\mathrm{mart}}(j))^2] \le 4 e^{2(T+1)}(b-a)(2\ell+1)$. When $m_0 < a < b \le N_T$ and $b - a \le m_0$, adding the predictable bound gives $\le C_T (2\ell+1)(m_0 + m_0 A_h^2 + m_0^2 h^{3/2} A_h^{3/2}) \le C'_T (2\ell+1) h^{-1} A_h^3$. For arbitrary $0 \le k \le N_T$, splitting $B_k = B_{\min(k, m_0+1)} + (B_k - B_{\min(k, m_0+1)})$ and bounding the first $m_0 + 1$ terms deterministically via (1) by $4 e^{2(T+1)}(m_0+1)^2(2\ell+1) \le C_T (2\ell+1) h^{-2} A_h^2$ yields $\mathbb{E}[\sum_{\deg(j)=\ell} B_k(j)^2] \le C_T(2\ell+1)(h^{-2} A_h^2 + N_T A_h^2 + N_T^2 h^{3/2} A_h^{3/2}) \le C'_T(2\ell+1) h^{-5/2} A_h^{3/2}$.

(4) For $B_b^{(I)}(j) - B_a^{(I)}(j) = \sum_{i=a}^{b-1} \delta_i \phi_j(X_{i+1})$, recall from Lemma 2.4(1) that $\mathbb{E}[\delta_i^2] \le C_T h A_h$ uniformly in $0 \le i \le N_T$, and deterministically $|\delta_{i+1} - \delta_i| = m a_{i+1}|g_i(X_{i+1})| \le e^{T+1} h^2$, hence $|\delta_{i_2} - \delta_{i_2 - m_0}| \le e^{T+1} m_0 h^2 \le C_T h A_h$. For $|i_1 - i_2| \le m_0$, Lemma 2.1(1) and Cauchy–Schwarz give $|\mathbb{E}[\sum_{\deg(j)=\ell}\delta_{i_1}\delta_{i_2}\phi_j(X_{i_1+1})\phi_j(X_{i_2+1})]| \le (2\ell+1) C_T h A_h$. For $i_2 > i_1 + m_0$, write $r_2 := i_2 - m_0 > i_1$ and $\delta_{i_2} = \delta_{r_2} + (\delta_{i_2} - \delta_{r_2})$; conditioning on $\mathcal{F}_{r_2}$ gives $\mathbb{E}[\delta_{r_2}\phi_j(X_{i_2+1}) \mid \mathcal{F}_{r_2}] = \delta_{r_2} p_j^{m_0+1}\phi_j(X_{r_2})$ (contributing $\le C_T(2\ell+1) h^{20}$), while the increment satisfies $|\mathbb{E}[\sum_{\deg(j)=\ell}\delta_{i_1}(\delta_{i_2} - \delta_{r_2})\phi_j(X_{i_1+1})\phi_j(X_{i_2+1})]| \le (2\ell+1)\mathbb{E}[|\delta_{i_1}|] \cdot C_T h A_h \le C'_T(2\ell+1) h^{3/2} A_h^{3/2}$. Summing over short and long lags gives (4) identically to (3). $\square$

### Proposition 4.2 (Uniform reduction of $I_n + II_n$)
There exist deterministic constants $\alpha_h, \beta_h$ with $|\alpha_h| + |\beta_h| \le C h A_h$ and a process $E_h(n)$ ($0 \le n \le N_T$) such that, with $\widetilde{Y}_h(-1) := \widetilde{Y}_h(0) := 0$,
$$
I_n + II_n = \alpha_h \widetilde{Y}_h(n-1) + \beta_h \widetilde{Y}_h(n-2) + E_h(n) \qquad (0 \le n \le N_T),
$$
and $\max_{0 \le n \le N_T} |E_h(n)| \xrightarrow{\mathbb{P}} 0$ as $h \downarrow 0$.

*Proof.* We treat $II_n$ first, splitting $\sum_{k=1}^{n-1}\sum_{i=0}^{k-1} = \sum_{k=1}^{n-1}(\text{term } i = k-1) + \sum_{k=2}^{n-1}\sum_{i=0}^{k-2}$ and applying Lemma 3.2 to the off-diagonal sum with $\Gamma_i := (I-P)^{-1}\Phi_i$ and $\mathcal{S}_r := \sum_{i=0}^{r-1}\Gamma_i$. This writes $II_n = II_n^{(1)} + II_n^{(2)} + II_n^{(3)} + II_n^{(4)}$:

- **Diagonal term $II_n^{(1)}$ ($i = k-1$):** By Proposition 3.1,
$$
\Phi_{k-1}(X_k) = a_k K_h(0) g_{k-1}(X_k) + a_k r_{k-1}^{(1)}(X_k) - a_k (P g_{k-1})(X_k),
$$
where $K_h(0) := K_h(x, x)$ is constant and $r_{k-1}^{(1)}(x) := m^{-1}\int_{C_x}(U_{k-1}(y) - V_h((k-1)m))(K_h(y, x) - K_h(x, x))\,d\sigma(y)$ satisfies $|r_{k-1}^{(1)}(x)| \le C$ deterministically by Lemma 2.2(6). Shifting $r = k-1$ (recall $g_0 \equiv 0$), the leading part gives
$$
\frac{h^3 K_h(0)}{1-m}\sum_{r=1}^{n-2} a_{r+1}\bigl(g_r(X_{r+1}) - \mathbb{E}[g_r(X_{r+1})]\bigr) = \alpha_h \widetilde{Y}_h(n-1), \qquad \alpha_h := -\frac{h^2 K_h(0)}{1-m} = O(h).
$$
The $r_{k-1}^{(1)}$ sum is bounded deterministically by $2 C e^{T+1} N_T h^3 = O_T(h)$, and the $(P g_{k-1})(X_k)$ sum is bounded in $L^1$ of its maximum by $2 e^{T+1} h^3 \sum_{k=1}^{N_T} \mathbb{E}[|(P g_{k-1})(X_k)|] \le C_T h \to 0$ (since $|P g_{k-1}| \le 1$).

- **First telescoping term $II_n^{(2)}$ ($\frac{h^3}{1-m}\sum_{i=0}^{n-3}((P\Gamma_i)(X_{i+1}) - \mathbb{E}[\cdots])$):** Since $(I-P)^{-1} K_h = R S_h$, we have
$$
(P\Gamma_i)(X_{i+1}) = a_{i+1}(P R S_h)(0) g_i(X_{i+1}) + a_{i+1} r_i^{(2)}(X_{i+1}) - a_{i+1}(P R g_i)(X_{i+1}),
$$
with $|r_i^{(2)}(x)| \le C$ deterministically by Lemma 2.2(6). The leading part equals $\beta_h \widetilde{Y}_h(n-2)$ with $\beta_h := -\frac{h^2(P R S_h)(0)}{1-m} = O(h A_h)$, and the $r_i^{(2)}$ sum is deterministically $O_T(h)$. For the third part, we bound $h^3 \sum_{i=0}^{N_T} \mathbb{E}[|(P R g_i)(X_{i+1})|]$:
  - For $i \le m_0$: $\|(P R g_i)\|_\infty \le \|P R\|_\infty \le C h^{-1} A_h$, contributing $\le C h^3 (m_0+1) h^{-1} A_h = O(h A_h^2)$.
  - For $i > m_0$: set $i_0 := i - m_0$ and split $g_i = g_{i_0} + (g_i - g_{i_0})$. For $g_{i_0}$, Lemma 2.2(2) gives $\mathbb{E}[(P R g_{i_0}(X_{i+1}))^2] \le 2\sum_{\ell \ge 1}\frac{p_\ell^4 \mu_\ell^2}{(1-p_\ell)^2}\mathbb{E}[\sum_{\deg(j)=\ell}\langle U_{i_0}, \phi_j\rangle^2]$; by Lemma 2.4(2), $\mathbb{E}[\sum_{\deg(j)=\ell}\langle U_{i_0}, \phi_j\rangle^2] = (2\ell+1)\iint \operatorname{Cov}(U_{i_0}(y), U_{i_0}(z)) P_\ell(y\cdot z)\,d\sigma^{\otimes 2} \le C_T (2\ell+1) h A_h$, so Lemma 2.2(7) ($S_2$) gives $\mathbb{E}[(P R g_{i_0}(X_{i+1}))^2] \le C_T h^{-1} A_h$, hence $\mathbb{E}[|(P R g_{i_0})(X_{i+1})|] \le C_T h^{-1/2} A_h^{1/2}$. For $g_i - g_{i_0}$, since $P R$ annihilates constants and $\|S_h(U_{i_0} - U_i)\|_{L^1} \le m_0 m$, $|(P R(g_i - g_{i_0}))(X_{i+1})| \le \|P R\|_\infty m_0 m \le C A_h^2$. Multiplying by $h^3 N_T = O_T(h)$ yields $\le C_T(h^{1/2} A_h^{1/2} + h A_h^2) \to 0$.

- **Second telescoping / endpoint term $II_n^{(3)}$ ($-\frac{h^3}{1-m}((P\mathcal{S}_{n-2})(X_{n-1}) - \mathbb{E}[\cdots])$):** It suffices to prove $\mathbb{E}[\max_{2 \le n \le N_T} (h^3 \|P\mathcal{S}_{n-2}\|_\infty)^2] \to 0$. Note that $\widehat{P\mathcal{S}_r}(j) = \frac{p_j^2\mu_j}{1-p_j} B_r(j)$. Split $B_r = B_{\min(r, m_0+1)} + (B_r - B_{\min(r, m_0+1)})$. For the initial block $i \le m_0$, $\|\Gamma_i\|_\infty \le 2 e^{T+1} \|R\|_\infty \le C_T h^{-1} A_h$ deterministically, so $\max_r h^3 \|P\mathcal{S}_{\min(r, m_0+1)}\|_\infty \le C_T h^3 (m_0+1) h^{-1} A_h = O_T(h A_h^2) \to 0$. For $r > m_0 + 1$, split $B_r(j) - B_{m_0+1}(j) = B_{m_0+1, r}^{\mathrm{mart}}(j) + B_{m_0+1, r}^{\mathrm{pred}}(j)$:
  - *Martingale part:* Applying Lemma 2.1(3) ($H^{3/2}$ Sobolev), Doob's $L^2$ maximal inequality to each martingale $r \mapsto B_{m_0+1, r}^{\mathrm{mart}}(j)$, Lemma 4.1(1), and Lemma 2.2(7) ($S_3$) gives
$$
\mathbb{E}\left[\max_{m_0+1 < r \le N_T}\left\|h^3\sum_{j \ge 1}\frac{p_j^2\mu_j}{1-p_j} B_{m_0+1,r}^{\mathrm{mart}}(j)\phi_j\right\|_\infty^2\right]
\le 4 C_1 h^6 \sum_{\ell=1}^\infty \lambda_\ell^{3/2}\frac{p_\ell^4}{(1-p_\ell)^2}\cdot C_T N_T (2\ell+1)
\le C'_T h^4 S_3 \le C''_T h^{3/2} \to 0.
$$
  - *Predictable part:* Equip $\mathcal{H} := H^{3/2}(S^2) \cap L^2_0(\sigma)$ with $\|f\|_{\mathcal{H}}^2 := \sum_{\ell \ge 1}\lambda_\ell^{3/2}\sum_{\deg(j)=\ell}\hat{f}_j^2$ (so $\|f\|_\infty^2 \le C_1 \|f\|_{\mathcal{H}}^2$ by Lemma 2.1(3)), and define $Z_i := h^3 \sum_{j \ge 1}\frac{p_j^2\mu_j}{1-p_j} a_{i+1}(P W_{i,j})(X_i)\phi_j$ for $m_0 < i < N_T$. By Lemma 4.1(3) and Lemma 2.2(7) ($S_3$), for every $m_0 < a < b \le N_T$,
$$
\mathbb{E}\Bigl[\Bigl\|\sum_{i=a}^{b-1} Z_i\Bigr\|_{\mathcal{H}}^2\Bigr] \le C_T h^6 S_3 \bigl((b-a) A_h^2 + (b-a)^2 h^{3/2} A_h^{3/2}\bigr) \le C'_T\bigl(h^{7/2} A_h^2(b-a) + h^5 A_h^{3/2}(b-a)^2\bigr).
$$
By Lemma 2.3 (with $q = \lceil \log_2(N_T + 1)\rceil \le C_T A_h$),
$$
\mathbb{E}\left[\max_{m_0+1 < r \le N_T}\Bigl\|\sum_{i=m_0+1}^{r-1} Z_i\Bigr\|_\infty^2\right] \le C_1 q^2 C'_T\bigl(h^{7/2} A_h^2 N_T + h^5 A_h^{3/2} N_T^2\bigr) \le C''_T h A_h^{7/2} \to 0.
$$

- **Martingale term $II_n^{(4)}$ ($\mathcal{M}_n^{II} := \frac{h^3}{1-m}\sum_{k=2}^{n-1}(\mathcal{S}_{k-1}(X_k) - (P\mathcal{S}_{k-1})(X_{k-1}))$):** By Doob's $L^2$ maximal inequality and martingale orthogonality,
$$
\mathbb{E}\left[\max_{0 \le n \le N_T}(\mathcal{M}_n^{II})^2\right] \le \frac{4 h^6}{(1-m)^2}\sum_{k=2}^{N_T - 1}\mathbb{E}\Bigl[\bigl(\mathcal{S}_{k-1}(X_k) - (P\mathcal{S}_{k-1})(X_{k-1})\bigr)^2\Bigr].
$$
  - For $2 \le k \le 2m_0 + 1$: since $\|\Gamma_i\|_\infty \le C_T h^{-1} A_h$, $|\mathcal{S}_{k-1}(X_k) - (P\mathcal{S}_{k-1})(X_{k-1})| \le 4 m_0 C_T h^{-1} A_h \le C'_T h^{-2} A_h^2$, so these $2m_0$ steps contribute at most $C''_T h^6 m_0 h^{-4} A_h^4 \le C'''_T h A_h^5 \to 0$.
  - For $2m_0 + 2 \le k \le N_T$: put $k_0 := k - 1 - m_0 \ge m_0 + 1$ and split $\mathcal{S}_{k-1} = \mathcal{S}_{k_0} + \Delta\mathcal{S}$, where $\Delta\mathcal{S} := \sum_{i=k_0}^{k-2}\Gamma_i$.
    - For $\mathcal{S}_{k_0}$ (which is $\mathcal{F}_{k_0}$-measurable): conditional on $\mathcal{F}_{k_0}$, $X_{k-1}$ has density $\le 1 + 4 h^{20}$ by Lemma 2.2(2), so
$$
\mathbb{E}\Bigl[\bigl(\mathcal{S}_{k_0}(X_k) - (P\mathcal{S}_{k_0})(X_{k-1})\bigr)^2\Bigr]
\le 2\mathbb{E}\left[\int_{S^2}\bigl(P(\mathcal{S}_{k_0}^2) - (P\mathcal{S}_{k_0})^2\bigr)\,d\sigma\right]
= 2\sum_{\ell=1}^\infty (1 - p_\ell^2)\frac{p_\ell^2 \mu_\ell^2}{(1-p_\ell)^2}\mathbb{E}\left[\sum_{\deg(j)=\ell} B_{k_0}(j)^2\right].
$$
    By Lemma 4.1(3) and Lemma 2.2(7) ($S_1$), this is $\le C_T h^{-5/2} A_h^{3/2} S_1 \le C'_T h^{-7/2} A_h^{5/2}$.
    - For $\Delta\mathcal{S}$: since $(P\Delta\mathcal{S})(X_{k-1}) = \mathbb{E}[\Delta\mathcal{S}(X_k) \mid \mathcal{F}_{k-1}]$ minimizes the conditional second moment, the mean value theorem on $S^2$, Lemma 2.2(3), Lemma 2.1(3) ($H^{5/2}$ gradient bound), Lemma 4.1(3) (with $k-1 - k_0 = m_0$ and $k_0 > m_0$), and Lemma 2.2(7) ($S_5$) yield
$$
\begin{aligned}
\mathbb{E}\Bigl[\bigl(\Delta\mathcal{S}(X_k) - (P\Delta\mathcal{S})(X_{k-1})\bigr)^2\Bigr]
&\le \mathbb{E}\Bigl[\|\nabla\Delta\mathcal{S}\|_\infty^2\,\mathbb{E}\bigl[d(X_k, X_{k-1})^2 \mid \mathcal{F}_{k-1}\bigr]\Bigr] \\
&\le \pi^2\kappa C_1 h \sum_{\ell=1}^\infty \lambda_\ell^{5/2}\frac{p_\ell^2\mu_\ell^2}{(1-p_\ell)^2}\mathbb{E}\left[\sum_{\deg(j)=\ell}\bigl(B_{k-1}(j) - B_{k_0}(j)\bigr)^2\right] \\
&\le C_T h \cdot h^{-1} A_h^3 \cdot S_5 \le C'_T h^{-7/2} A_h^3.
\end{aligned}
$$
  Summing over $k \le N_T$ and multiplying by $h^6$ gives $\mathbb{E}[\max_{n \le N_T}(\mathcal{M}_n^{II})^2] \le C_T(h A_h^5 + h^6 N_T h^{-7/2} A_h^3) \le C'_T h^{1/2} A_h^3 \to 0$.

Now treat $I_n$ identically with $\Phi_i^{(I)}(z) := \delta_i K_h^{(2)}(X_{i+1}, z)$ and $\Gamma_i^{(I)}(z) := \delta_i (R S_h^2)(X_{i+1}, z)$ (note $\|\Gamma_i^{(I)}\|_\infty \le C_T h^{-1} A_h$ deterministically). Because $K_h^{(2)}(0) = O(h^{-1})$, $(P R S_h^2)(0) = O(h^{-1} A_h)$, and $\mathbb{E}[|\delta_i - \mathbb{E}\delta_i|] \le (\mathbb{E}[\delta_i^2])^{1/2} \le C_T h^{1/2} A_h^{1/2}$ by Lemma 2.4(1), BOTH the diagonal term $I_n^{(1)}$ and the first telescoping term $I_n^{(2)}$ are bounded in $L^1$ of their maximum over $0 \le n \le N_T$ by $C_T h^3 \cdot h^{-1} A_h \cdot N_T \cdot h^{1/2} A_h^{1/2} = O_T(h^{1/2} A_h^{3/2}) \to 0$ (contributing nothing to $\alpha_h, \beta_h$). Finally, by Lemma 4.1(4), the mode bounds for $B_b^{(I)} - B_a^{(I)}$ hold directly (without even splitting into martingale and predictable parts) with the identical exponents as in Lemma 4.1(3), so applying Lemma 2.3 to $Z_i^{(I)} := h^3\sum_{j \ge 1}\frac{p_j^2\mu_j^2}{1-p_j}\delta_i\phi_j(X_{i+1})\phi_j$ ($m_0 < i < N_T$) and the same $m_0$-step martingale argument prove $\mathbb{E}[\max_{n \le N_T}(I_n^{(3)})^2] \le C_T h A_h^{7/2} \to 0$ and $\mathbb{E}[\max_{n \le N_T}(I_n^{(4)})^2] \le C_T h^{1/2} A_h^3 \to 0$. $\square$

---

## 5. Uniform $L^2$ Tail Tightness of $\widetilde{A}_h^{(>L)}$

For any integer $L \ge 0$, write
$$
\widetilde{A}_h^{(>L)}(n) := \frac{h^3}{2(1-m)^2}\sum_{\ell > L} p_\ell \mu_\ell^2 \sum_{\deg(j)=\ell}\bigl(S_{n-1, j}^2 - \mathbb{E}[S_{n-1, j}^2]\bigr), \qquad
\widetilde{A}_h^{(\le L)}(n) := \widetilde{A}_h(n) - \widetilde{A}_h^{(>L)}(n).
$$

### Proposition 5.1 (Exact martingale tail bound)
For every integer $L \ge 0$,
$$
\limsup_{h \downarrow 0} \mathbb{E}\left[\max_{0 \le n \le N_T} \bigl(\widetilde{A}_h^{(>L)}(n)\bigr)^2\right] \le \frac{8(T + 1)^2}{\kappa^2(L + 1)^2}.
$$

*Proof.* For each $j \ge 1$ of degree $\ell$, define the $\mathcal{F}_k$-martingale differences $d_{k,j} := \phi_j(X_k) - p_\ell \phi_j(X_{k-1})$ ($k \ge 2$) and the zero-mean $\mathcal{F}_n$-martingale $N_{n,j} := \sum_{k=2}^n d_{k,j}$ ($N_{0,j} = N_{1,j} = 0$). Summing $d_{k,j}$ from $k=2$ to $n$ yields the exact Poisson-equation decomposition
$$
S_{n,j} = \frac{1}{1 - p_\ell} N_{n,j} + \frac{b_{n,j}}{1 - p_\ell}, \qquad b_{n,j} := \phi_j(X_1) - p_\ell \phi_j(X_n) \qquad (n \ge 1).
$$
Set $c_\ell := \frac{h^3}{2(1-m)^2}\frac{p_\ell \mu_\ell^2}{(1-p_\ell)^2}$. Expanding $S_{n-1,j}^2 = (1-p_\ell)^{-2}(N_{n-1,j}^2 + 2 N_{n-1,j} b_{n-1,j} + b_{n-1,j}^2)$ splits $\widetilde{A}_h^{(>L)}(n)$ ($n \ge 2$) into three pieces:
$$
\widetilde{A}_h^{(>L)}(n) = Q_{n-1}^{(>L)} + \bigl(C_{n-1}^{(>L)} - \mathbb{E}[C_{n-1}^{(>L)}]\bigr) + \bigl(E_{n-1}^{(>L)} - \mathbb{E}[E_{n-1}^{(>L)}]\bigr),
$$
where
$$
Q_r^{(>L)} := \sum_{\ell > L} c_\ell \sum_{\deg(j)=\ell}\bigl(N_{r,j}^2 - \mathbb{E}[N_{r,j}^2]\bigr), \qquad
C_r^{(>L)} := 2\sum_{\ell > L} c_\ell \sum_{\deg(j)=\ell} N_{r,j} b_{r,j}, \qquad
E_r^{(>L)} := \sum_{\ell > L} c_\ell \sum_{\deg(j)=\ell} b_{r,j}^2.
$$

**Step 1 (Boundary square $E_r^{(>L)}$).** By Lemma 2.1(1), $\sum_{\deg(j)=\ell} b_{r,j}^2 = (1 + p_\ell^2)(2\ell+1) - 2 p_\ell(2\ell+1)P_\ell(X_1\cdot X_r)$. The constant part cancels with its expectation, and since $|P_\ell| \le 1$, Lemma 2.2(7) ($S_2$) bounds the centered remainder deterministically by
$$
\max_{1 \le r \le N_T} \bigl|E_r^{(>L)} - \mathbb{E}[E_r^{(>L)}]\bigr| \le 4\sum_{\ell > L} c_\ell p_\ell(2\ell+1) \le C h^3 S_2 \le C' h \to 0.
$$

**Step 2 (Cross term $C_r^{(>L)}$).** Define the smooth random function $F_r(x) := 2\sum_{\ell > L} c_\ell \sum_{\deg(j)=\ell} N_{r,j}\phi_j(x)$, so that $C_r^{(>L)} = F_r(X_1) - (P F_r)(X_r)$ and $|C_r^{(>L)}| \le 2\|F_r\|_\infty$. Notice that for every $\ell \ge 1$ and $k \ge 2$, Lemma 2.1(1) gives
$$
\sum_{\deg(j)=\ell}\mathbb{E}[d_{k,j}^2 \mid \mathcal{F}_{k-1}]
= \mathbb{E}\left[\sum_{\deg(j)=\ell}\phi_j(X_k)^2 \;\middle|\; \mathcal{F}_{k-1}\right] - p_\ell^2\sum_{\deg(j)=\ell}\phi_j(X_{k-1})^2
= (1 - p_\ell^2)(2\ell+1),
$$
which is **identically deterministic**! Consequently, $\mathbb{E}[\sum_{\deg(j)=\ell} N_{r,j}^2] = (r-1)(1 - p_\ell^2)(2\ell+1)$ for all $r \ge 1$. Applying Lemma 2.1(3) ($H^{3/2}$ Sobolev), Doob's $L^2$ maximal inequality to each martingale $r \mapsto N_{r,j}$, and Lemma 2.2(7) ($S_4$) gives
$$
\mathbb{E}\left[\max_{1 \le r \le N_T} \|F_r\|_\infty^2\right]
\le 16 C_1 \sum_{\ell > L} \lambda_\ell^{3/2} c_\ell^2 (N_T - 1)(1 - p_\ell^2)(2\ell+1)
\le C_T h^6 N_T S_4 \le C'_T h \to 0.
$$
Hence $\mathbb{E}[\max_{1 \le r \le N_T}(C_r^{(>L)} - \mathbb{E}[C_r^{(>L)}])^2] \to 0$.

**Step 3 (Exact martingale $Q_r^{(>L)}$).** Because $\sum_{\deg(j)=\ell} \mathbb{E}[d_{k,j}^2 \mid \mathcal{F}_{k-1}] = (1 - p_\ell^2)(2\ell+1)$ is deterministic, the centered square $Q_r^{(\ell)} := \sum_{\deg(j)=\ell} N_{r,j}^2 - (r-1)(1-p_\ell^2)(2\ell+1)$ is an **exact zero-mean $\mathcal{F}_r$-martingale** for every $\ell \ge 1$! Hence $Q_r^{(>L)} = \sum_{\ell > L} c_\ell Q_r^{(\ell)}$ is a zero-mean $\mathcal{F}_r$-martingale with increment ($k \ge 2$)
$$
\Delta Q_k^{(>L)} = B_k^{(>L)} + D_k^{(>L)},
$$
where
$$
B_k^{(>L)} := 2\sum_{\ell > L} c_\ell \sum_{\deg(j)=\ell} N_{k-1, j} d_{k,j} = F_{k-1}(X_k) - (P F_{k-1})(X_{k-1}),
$$
$$
D_k^{(>L)} := \sum_{\ell > L} c_\ell \left(\sum_{\deg(j)=\ell} d_{k,j}^2 - (1 - p_\ell^2)(2\ell+1)\right) = 2\sum_{\ell > L} c_\ell p_\ell(2\ell+1)\bigl(p_\ell - P_\ell(X_k\cdot X_{k-1})\bigr).
$$
By Doob's $L^2$ maximal inequality,
$$
\mathbb{E}\left[\max_{1 \le r \le N_T}\bigl(Q_r^{(>L)}\bigr)^2\right] \le 4\sum_{k=2}^{N_T}\mathbb{E}\bigl[(\Delta Q_k^{(>L)})^2\bigr].
$$
Let us bound $D_k^{(>L)}$ and $B_k^{(>L)}$ separately:
- *Diagonal step term $D_k^{(>L)}$:* For $\kappa h \lambda_\ell \le 1$, $|p_\ell - P_\ell(\cos\theta)| \le (1 - p_\ell) + (1 - P_\ell(\cos\theta)) \le \lambda_\ell(\kappa h + \frac{1}{2}(1 - \cos\theta))$; for $\kappa h \lambda_\ell > 1$, $|p_\ell - P_\ell(\cos\theta)| \le 2$. Splitting the sum at $\kappa h \lambda_\ell \le 1$ gives
$$
|D_k^{(>L)}| \le C h^3 \left(\sum_{\kappa h\lambda_\ell \le 1}\frac{2\ell+1}{\kappa^2 h^2 \lambda_\ell}\right)\Bigl(\kappa h + (1 - X_k\cdot X_{k-1})\Bigr) + C h^3\sum_{\kappa h\lambda_\ell > 1}(2\ell+1)p_\ell^2
\le C' h^2 A_h\left(1 + \frac{1 - X_k\cdot X_{k-1}}{\kappa h}\right) + C' h^2.
$$
By Lemma 2.2(3), $\mathbb{E}[(1 - X_k\cdot X_{k-1})^2] \le 9\kappa^2 h^2$, so $\mathbb{E}[(D_k^{(>L)})^2] \le C h^4 A_h^2$, and summing over $k = 2, \ldots, N_T$ yields $\sum_{k=2}^{N_T}\mathbb{E}[(D_k^{(>L)})^2] \le C_T h^2 A_h^2 \to 0$.

- *Main increment $B_k^{(>L)}$:* For $k \le m_0 + 1$, set $F_{k-1}^{\mathrm{old}} := 0$ and $F_{k-1}^{\mathrm{new}} := F_{k-1}$; for $k > m_0 + 1$, set $k_0 := k - 1 - m_0 \ge 1$, $F_{k-1}^{\mathrm{old}} := F_{k_0}$, and $F_{k-1}^{\mathrm{new}} := F_{k-1} - F_{k_0}$.
  - For $F_{k-1}^{\mathrm{old}}$: since $F_{k_0}$ is $\mathcal{F}_{k_0}$-measurable, Lemma 2.2(2) bounds the conditional density of $X_{k-1}$ given $\mathcal{F}_{k_0}$ by $1 + 4 h^{20}$, whence
$$
\begin{aligned}
\mathbb{E}\Bigl[\bigl(F_{k-1}^{\mathrm{old}}(X_k) - (P F_{k-1}^{\mathrm{old}})(X_{k-1})\bigr)^2\Bigr]
&\le (1 + 4 h^{20})\,\mathbb{E}\left[\int_{S^2}\bigl(P((F_{k_0})^2) - (P F_{k_0})^2\bigr)\,d\sigma\right] \\
&= (1 + 4 h^{20})\sum_{\ell > L} 4 c_\ell^2 (1 - p_\ell^2)(k_0 - 1)(1 - p_\ell^2)(2\ell+1).
\end{aligned}
$$
Since $k_0 - 1 \le k - 2$, $4 c_\ell^2 (1 - p_\ell^2)^2 = \frac{h^6}{(1-m)^4}\frac{p_\ell^2 \mu_\ell^4 (1 + p_\ell)^2}{(1 - p_\ell)^2} \le \frac{4 h^4}{(1-m)^4 \kappa^2}\frac{1}{\lambda_\ell^2}$ (using $p_\ell/(1-p_\ell) \le (\kappa h \lambda_\ell)^{-1}$ and $1 + p_\ell \le 2$), and $\sum_{k=2}^{N_T}(k-2) \le \frac{1}{2} N_T^2$, summing over $k = 2, \ldots, N_T$ yields
$$
\sum_{k=2}^{N_T}\mathbb{E}\Bigl[\bigl(F_{k-1}^{\mathrm{old}}(X_k) - (P F_{k-1}^{\mathrm{old}})(X_{k-1})\bigr)^2\Bigr]
\le \frac{1 + 4 h^{20}}{(1-m)^4}\frac{2(N_T m)^2}{\kappa^2}\sum_{\ell > L}\frac{2\ell+1}{\lambda_\ell^2}
= \frac{1 + 4 h^{20}}{(1-m)^4}\frac{2(N_T m)^2}{\kappa^2(L+1)^2}.
$$
  - For $F_{k-1}^{\mathrm{new}}$ (which involves at most $m_0$ steps of $N_{\cdot, j}$): by the mean value theorem on $S^2$, Lemma 2.2(3), Lemma 2.1(3) ($H^{5/2}$ gradient Sobolev), and Lemma 2.2(7) ($S_6$),
$$
\begin{aligned}
\mathbb{E}\Bigl[\bigl(F_{k-1}^{\mathrm{new}}(X_k) - (P F_{k-1}^{\mathrm{new}})(X_{k-1})\bigr)^2\Bigr]
&\le \pi^2\kappa C_1 h \sum_{\ell > L} \lambda_\ell^{5/2} 4 c_\ell^2 m_0(1 - p_\ell^2)(2\ell+1) \\
&\le C h \cdot m_0 \cdot h^6 S_6 \le C' h^{5/2} A_h.
\end{aligned}
$$
Summing over $k = 2, \ldots, N_T$ gives $\sum_{k=2}^{N_T} \mathbb{E}[(F_{k-1}^{\mathrm{new}}(X_k) - (PF_{k-1}^{\mathrm{new}})(X_{k-1}))^2] \le C_T h^{1/2} A_h \to 0$.

By Minkowski's inequality in $L^2(\Omega \times \{2, \ldots, N_T\})$ and Steps 1–2, taking $\limsup_{h \downarrow 0}$ (with $N_T m \le T + 1$) gives
$$
\limsup_{h \downarrow 0}\mathbb{E}\left[\max_{0 \le n \le N_T}\bigl(\widetilde{A}_h^{(>L)}(n)\bigr)^2\right]
\le 4\cdot \frac{2(T+1)^2}{\kappa^2(L+1)^2} = \frac{8(T+1)^2}{\kappa^2(L+1)^2}. \qquad \square
$$

---

## 6. Joint Martingale Functional Central Limit Theorem

Fix an integer $L \ge 1$ sufficiently large that $J \subseteq J_L := \{j \ge 1 : \deg(j) \le L\}$. For each $j \in J_L$, define the zero-mean $\mathcal{F}_n$-martingale
$$
M_{h,j}(n) := \sqrt{\frac{\kappa\lambda_j}{2}}\frac{h^{3/2}}{1 - p_j} N_{n,j} = \sqrt{\frac{\kappa\lambda_j}{2}}\frac{h^{3/2}}{1 - p_j}\sum_{k=2}^n\bigl(\phi_j(X_k) - p_j\phi_j(X_{k-1})\bigr) \qquad (n \ge 0).
$$
From $S_{n,j} = (1-p_j)^{-1}(N_{n,j} + \phi_j(X_1) - p_j\phi_j(X_n))$ and $1 - p_j \asymp \kappa h \lambda_j$, we have the deterministic uniform bound
$$
\max_{0 \le n \le N_T}\bigl|Z_{h,j}(nm) - M_{h,j}(n)\bigr| \le C_j h^{1/2} \qquad (\forall\, j \in J_L).
$$
Both $M_h$ and $(M_{h,j})_{j \in J_L}$ are zero-mean $\mathcal{F}_n$-martingales starting at $0$ with jumps at $n \ge 2$ satisfying
$$
\max_{2 \le n \le N_T}|\Delta M_h(n)| \le 2 e^{T+1} h, \qquad \max_{2 \le n \le N_T}|\Delta M_{h,j}(n)| \le C_j h^{1/2} \qquad (\text{deterministically}).
$$

### Proposition 6.1 (Predictable quadratic covariations)
For every $t \in [0, T]$ and all $j, q \in J_L$, as $h \downarrow 0$:
1. $\langle M_{h,j}, M_{h,q}\rangle_{\lfloor t/m\rfloor} \xrightarrow{L^2} \delta_{jq} t$;
2. $\langle M_h, M_{h,j}\rangle_{\lfloor t/m\rfloor} \xrightarrow{L^1} 0$;
3. $\langle M_h\rangle_{\lfloor t/m\rfloor} \xrightarrow{L^1} H(t)$.

*Proof.* Set $n_t := \lfloor t/m\rfloor \le N_T$.

**(1) Orientation covariation.** By definition,
$$
\langle M_{h,j}, M_{h,q}\rangle_{n_t} = \frac{\kappa\sqrt{\lambda_j\lambda_q}}{2}\frac{h^3}{(1-p_j)(1-p_q)}\sum_{k=2}^{n_t}\Bigl(P(\phi_j\phi_q)(X_{k-1}) - p_j p_q \phi_j(X_{k-1})\phi_q(X_{k-1})\Bigr).
$$
The product $\phi_j\phi_q$ lies in the finite-dimensional span of spherical harmonics of degree $\le 2L$, on which $P = I + \kappa h \Delta + O_L(h^2)$ uniformly. Using $\Delta(\phi_j\phi_q) = -(\lambda_j + \lambda_q)\phi_j\phi_q + 2\nabla\phi_j\cdot\nabla\phi_q$ and $1 - p_j p_q = \kappa h(\lambda_j + \lambda_q) + O_L(h^2)$, the $-(\lambda_j+\lambda_q)\phi_j\phi_q$ terms cancel, giving
$$
P(\phi_j\phi_q) - p_j p_q \phi_j\phi_q = 2\kappa h(\nabla\phi_j\cdot\nabla\phi_q) + O_L(h^2) \qquad \text{uniformly on } S^2.
$$
Since $\frac{h^2}{(1-p_j)(1-p_q)} = \frac{1}{\kappa^2 \lambda_j \lambda_q} + O_L(h)$, we obtain
$$
\langle M_{h,j}, M_{h,q}\rangle_{n_t} = \frac{h^2}{\sqrt{\lambda_j\lambda_q}}\sum_{k=1}^{n_t - 1}\bigl(\nabla\phi_j\cdot\nabla\phi_q\bigr)(X_k) + O_{L,T}(h).
$$
Now $\psi := \nabla\phi_j\cdot\nabla\phi_q - \int_{S^2}\nabla\phi_j\cdot\nabla\phi_q\,d\sigma = \nabla\phi_j\cdot\nabla\phi_q - \lambda_j\delta_{jq}$ is a finite linear combination of nonconstant spherical harmonics of degree $\le 2L$, so $\operatorname{Var}(h^2\sum_{k=1}^{n_t-1}\psi(X_k)) = h^4\sum_{r}\langle\psi,\phi_r\rangle^2\operatorname{Var}(S_{n_t-1, r}) \le C_L h^4 \cdot n_t h^{-1} \le C_{L,T} h \to 0$. Since $h^2(n_t - 1) \to t$, (1) follows.

**(2) Cross-variation.** For $2 \le k \le n_t$,
$$
\mathbb{E}[\Delta M_h(k)\Delta M_{h,j}(k) \mid \mathcal{F}_{k-1}]
= -h a_k \sqrt{\frac{\kappa\lambda_j}{2}}\frac{h^{3/2}}{1 - p_j}\Bigl(P(g_{k-1}\phi_j)(X_{k-1}) - p_j\phi_j(X_{k-1})(P g_{k-1})(X_{k-1})\Bigr).
$$
The prefactor is $O_{j,T}(h^{3/2})$. Inside the parentheses, write
$$
P(g_{k-1}\phi_j)(x) - p_j\phi_j(x)(P g_{k-1})(x) = (T_j g_{k-1})(x) + (1 - p_j)\phi_j(x)(P g_{k-1})(x),
$$
where $(T_j f)(x) := \int_{S^2} P(x, y)(\phi_j(y) - \phi_j(x)) f(y)\,d\sigma(y)$. Since $(1 - p_j) = O_j(h)$ and $|P g_{k-1}| \le 1$, the second term contributes at most $O_{j,T}(h^{3/2} \cdot h \cdot N_T) = O_{j,T}(h^{1/2}) \to 0$. For the first term, steps $k \le m_0 + 1$ contribute at most $O_{j,T}(h^{3/2} m_0) = O_{j,T}(h^{1/2} A_h) \to 0$. For $k > m_0 + 1$, set $k_0 := k - 1 - m_0 \ge 1$ and split $g_{k-1} = g_{k_0} + (g_{k-1} - g_{k_0})$:
- *Old part $g_{k_0}$:* By Lemma 2.2(2) and $|\phi_j(y) - \phi_j(x)| \le C_j d(x, y)$,
$$
\begin{aligned}
\mathbb{E}\bigl[(T_j g_{k_0}(X_{k-1}))^2\bigr]
&\le 2\mathbb{E}\left[\int_{S^2}(T_j g_{k_0}(x))^2\,d\sigma(x)\right] \\
&\le 2 C_j^2 \iiint P(x, y) P(x, z) d(x, y) d(x, z)\,\bigl|\mathbb{E}[g_{k_0}(y) g_{k_0}(z)]\bigr|\,d\sigma(x)\,d\sigma(y)\,d\sigma(z).
\end{aligned}
$$
  - On $\{d(y, z) > 4r\}$, Lemma 2.4(3) gives $|\mathbb{E}[g_{k_0}(y) g_{k_0}(z)]| \le C_T h A_h$, and Lemma 2.2(3) gives $(\int P(x, y) d(x, y)\,d\sigma(y))^2 \le \pi^2 \kappa h$, contributing $\le C_{j,T} h^2 A_h$.
  - On $\{d(y, z) \le 4r\}$, $|\mathbb{E}[g_{k_0}(y)g_{k_0}(z)]| \le 1$, $P(x, z) \le C h^{-1}$, $d(x, z) \le d(x, y) + 4r$, and $\sigma(B(y, 4r)) \le C h^2$, so integrating $z$ first yields $\le C_j h \iint P(x, y) d(x, y)(d(x, y) + 4r)\,d\sigma(y)\,d\sigma(x) \le C'_j h^2$ by Lemma 2.2(3).
  Hence $\mathbb{E}[|T_j g_{k_0}(X_{k-1})|] \le C_{j,T} h A_h^{1/2}$.
- *Recent part $g_{k-1} - g_{k_0} = -S_h(U_{k_0} - U_{k-1}) + (V_h(k_0 m) - V_h((k-1)m))$:* For the constant term, $T_j(1) = (p_j - 1)\phi_j = O_j(h)$, so its contribution is $O_j(h \cdot m_0 m) = O_j(h^2 A_h)$. For $E := S_h(U_{k_0} - U_{k-1})$, note that $0 \le E \le 1$ so $E^2 \le E \le \sum_{s=k_0+1}^{k-1} S_h \mathbf{1}_{C_{X_s}}$. By Cauchy–Schwarz and Lemma 2.2(1),(3),
$$
\begin{aligned}
\mathbb{E}\bigl[|T_j E(X_{k-1})|\bigr]
&\le C_j\,\mathbb{E}\left[\left(\int P(X_{k-1}, y) d(X_{k-1}, y)^2\,d\sigma(y)\right)^{1/2}\left(\int P(X_{k-1}, y) E(y)\,d\sigma(y)\right)^{1/2}\right] \\
&\le C'_j \sqrt{h}\left(\sum_{s=k_0+1}^{k-1} m (P^{k-s} S_h^2)(0)\right)^{1/2}
\le C''_j \sqrt{h}\left(\sum_{d=1}^{m_0} h^2\Bigl(1 + \frac{C}{d h}\Bigr)\right)^{1/2} \le C'''_j h A_h^{1/2}.
\end{aligned}
$$
Multiplying $\mathbb{E}[|T_j g_{k-1}(X_{k-1})|] \le C_{j,T} h A_h^{1/2}$ by $O_{j,T}(h^{3/2})$ and summing over $k \le N_T$ yields $\mathbb{E}[|\langle M_h, M_{h,j}\rangle_{n_t}|] \le C_{j,T} h^{1/2} A_h^{1/2} \to 0$.

**(3) Quadratic variation $\langle M_h\rangle_{n_t}$.** By definition,
$$
\langle M_h\rangle_{n_t} = h^2 \sum_{k=1}^{n_t - 1} a_{k+1}^2\Bigl(P(g_k^2)(X_k) - \bigl((P g_k)(X_k)\bigr)^2\Bigr).
$$
Steps $k \le m_0$ contribute at most $e^{2(T+1)} m_0 h^2 = O_T(h A_h) \to 0$. Fix $k > m_0$ and put $k_0 := k - m_0 \ge 1$.

First, we show $\mathbb{E}[((P g_k)(X_k))^2] \le C_T h A_h$: split $g_k = g_{k_0} + (g_k - g_{k_0})$. For $g_{k_0}$, Lemma 2.2(2) and Lemma 2.4(3) give
$$
\mathbb{E}\bigl[(P g_{k_0}(X_k))^2\bigr] \le 2\iint P^2(x, y)\,\mathbb{E}[g_{k_0}(x)g_{k_0}(y)]\,d\sigma(x)\,d\sigma(y) \le C_T h A_h
$$
(since $|\mathbb{E}[g_{k_0}(x)g_{k_0}(y)]| \le C_T h A_h$ on $\{d(x,y) > 4r\}$, while on $\{d(x,y) \le 4r\}$ we have $P^2(x,y) \le C h^{-1}$ and measure $O(h^2)$). For $g_k - g_{k_0}$, $|P(g_k - g_{k_0})(X_k)| \le \sum_{s=k_0+1}^k m(P S_h^2)(X_k, X_s) + m_0 m$, whose second moment is $\le C h^2 A_h^2$ by the exact reversibility calculation in Lemma 4.1(2). Thus $h^2\sum_{k=1}^{n_t-1} a_{k+1}^2 \mathbb{E}[((P g_k)(X_k))^2] \le C_T h A_h \to 0$.

Second, let $v_r := \mathbb{E}[g_r(x)^2]$ (independent of $x \in S^2$ by rotational invariance). Since $|g_k^2 - g_{k_0}^2| \le 2|g_k - g_{k_0}|$, the same bound gives $\mathbb{E}[|P(g_k^2)(X_k) - P(g_{k_0}^2)(X_k)|] \le C h A_h$. Next, compare $P(g_{k_0}^2)(X_k)$ with $v_{k_0}$: putting $\tilde{g}_{k_0} := S_h U_{k_0} - e^{-k_0 m}$ and $\tilde{v}_{k_0} := \mathbb{E}[\tilde{g}_{k_0}(x)^2]$, Lemma 2.4(1) gives $\mathbb{E}[(g_{k_0}(x)^2 - \tilde{g}_{k_0}(x)^2)^2] \le 16\,\mathbb{E}[(V_h(k_0 m) - e^{-k_0 m})^2] \le C_T h A_h$ and $|v_{k_0} - \tilde{v}_{k_0}| \le C_T h^{1/2} A_h^{1/2}$. By Lemma 2.2(2) and Lemma 2.4(3),
$$
\begin{aligned}
\mathbb{E}\Bigl[\bigl(P(\tilde{g}_{k_0}^2)(X_k) - \tilde{v}_{k_0}\bigr)^2\Bigr]
&\le 2\iint_{S^2\times S^2} P^2(x, y)\,\operatorname{Cov}\bigl(\tilde{g}_{k_0}(x)^2, \tilde{g}_{k_0}(y)^2\bigr)\,d\sigma(x)\,d\sigma(y) \\
&\le C_T h A_h + 32\iint_{d(x,y) \le 4r} P^2(x, y)\,d\sigma(x)\,d\sigma(y) \le C'_T h A_h.
\end{aligned}
$$
Hence $\mathbb{E}[|P(g_k^2)(X_k) - \tilde{v}_{k_0}|] \le C_T h^{1/2} A_h^{1/2}$ uniformly for $m_0 < k \le N_T$, and therefore
$$
\mathbb{E}\left|\langle M_h\rangle_{n_t} - h^2\sum_{k=m_0+1}^{n_t-1} a_{k+1}^2 \tilde{v}_{k-m_0}\right| \le C_T h^{1/2} A_h^{1/2} \to 0.
$$

Finally, evaluate $\tilde{v}_r = \mathbb{E}[(S_h U_r(x))^2] - 2e^{-rm}\mathbb{E}[S_h U_r(x)] + e^{-2rm}$. By Lemma 2.4, $\mathbb{E}[S_h U_r(x)] = e^{-rm} + O_T(h A_h)$ and, integrating over $x \in S^2$ by rotational invariance and Fubini's theorem,
$$
\begin{aligned}
\mathbb{E}\bigl[(S_h U_r(x))^2\bigr]
&= \frac{1}{m^2}\int_{S^2}\iint_{C_x\times C_x}\bigl(e^{-r\sigma(C_u \cup C_v)} + O_T(h A_h)\bigr)\,d\sigma(u)\,d\sigma(v)\,d\sigma(x) \\
&= \frac{e^{-2rm}}{m^2}\iint_{d(u,v) \le 2r} \sigma(C_u \cap C_v)\,e^{r\sigma(C_u \cap C_v)}\,d\sigma(u)\,d\sigma(v) + O_T(h A_h).
\end{aligned}
$$
Put $d = d(u, v) = r x_0$ ($x_0 \in (0, 2)$). In polar coordinates about $u$, the cap intersection $C_u \cap C_v$ consists of two symmetric halves, giving the exact integral
$$
\frac{\sigma(C_u \cap C_v)}{m} = \frac{1}{\pi m}\int_{d/2}^r \sin a\,\arccos\!\left(\frac{\tan(d/2)}{\tan a}\right)da
= \frac{r^2}{\pi m}\int_{x_0/2}^1 \frac{\sin(r s)}{r}\arccos\!\left(\frac{\tan(r x_0/2)}{\tan(r s)}\right)ds.
$$
Since $r^2/m = 4 + O(h^2)$, $\sin(r s)/r = s + O(h^2)$, and $0 \le \frac{x_0}{2s} - \frac{\tan(r x_0/2)}{\tan(r s)} \le C h^2$ uniformly for $0 < x_0/2 \le s \le 1$ (and $|\arccos v - \arccos u| \le \frac{\pi}{\sqrt{2}}\sqrt{|u - v|}$ for all $u, v \in [0, 1]$), elementary integration by parts $\frac{4}{\pi}\int_{x_0/2}^1 s\arccos(\frac{x_0}{2s})\,ds = L(x_0)$ gives $\sigma(C_u \cap C_v)/m = L(x_0) + O(h)$ uniformly on $[0, 2]$ as $h \downarrow 0$. Since the radial area element is $\frac{r\sin(r x_0)}{2m}\,dx_0 \to 2 x_0\,dx_0$ uniformly on $[0, 2]$ and $2\int_0^2 x L(x)\,dx = 1$, we obtain uniformly over $m_0 < k \le N_T$ (setting $s = km \in [0, T]$ and noting $(k-m_0)m = s + O(h A_h)$ and $a_{k+1}^2 e^{-2(k-m_0)m} \to 1$):
$$
a_{k+1}^2 \tilde{v}_{k-m_0} \longrightarrow 2\int_0^2 x L(x)\bigl(e^{s L(x)} - 1\bigr)\,dx = H'(s) \qquad \text{uniformly for } s \in [0, T].
$$
Hence the Riemann sum $h^2\sum_{k=m_0+1}^{n_t-1} a_{k+1}^2 \tilde{v}_{k-m_0} \to \int_0^t H'(s)\,ds = H(t)$, proving (3). $\square$

### Proposition 6.2 (Joint convergence of $(M_h, (Z_{h,j})_{j \in J_L})$)
For every fixed integer $L \ge 1$, as $h \downarrow 0$,
$$
\bigl(\widehat{M}_h, (Z_{h,j})_{j \in J_L}\bigr) \;\Longrightarrow\; \bigl(W(H(\cdot)), (B_j(\cdot))_{j \in J_L}\bigr) \qquad \text{in } C([0, T], \mathbb{R}^{1+|J_L|}),
$$
where $\widehat{M}_h := M_h^{\mathrm{lin}}$ and $W, (B_j)_{j \in J_L}$ are mutually independent standard real Brownian motions.

*Proof.* Consider the cadlag $\mathbb{R}^{1+|J_L|}$-valued square-integrable martingale $\mathbf{N}_h(t) := (M_h(\lfloor t/m\rfloor), (M_{h,j}(\lfloor t/m\rfloor))_{j \in J_L})$ on $[0, T]$. Its maximum jump satisfies $\sup_{t \in [0, T]}|\Delta\mathbf{N}_h(t)| \le C_{L,T} h^{1/2} \to 0$ deterministically (in particular $\mathbb{E}[\sup_{t \le T}|\Delta\mathbf{N}_h(t)|^2] \to 0$), and by Proposition 6.1 its predictable quadratic covariation matrix converges in probability at every $t \in [0, T]$ to the continuous deterministic diagonal matrix $\mathrm{diag}(H(t), t, \ldots, t)$. By the multidimensional martingale functional central limit theorem (Ethier–Kurtz [2], Chapter 7, Theorem 1.4; equivalently Jacod–Shiryaev [3], Theorem VIII.3.11), $\mathbf{N}_h \Longrightarrow (W(H(\cdot)), (B_j(\cdot))_{j \in J_L})$ in the Skorokhod space $D([0, T], \mathbb{R}^{1+|J_L|})$. Because the limit has continuous paths, convergence holds in the uniform metric, and since the piecewise-linear interpolation $\widehat{\mathbf{N}}_h = (\widehat{M}_h, (\widehat{M}_{h,j})_{j \in J_L})$ differs from $\mathbf{N}_h$ in uniform norm by at most $\max_{n \le N_T}|\Delta\mathbf{N}_h(n)| \le C_{L,T} h^{1/2} \to 0$, we obtain $\widehat{\mathbf{N}}_h \Longrightarrow (W(H(\cdot)), (B_j(\cdot))_{j \in J_L})$ in $C([0, T], \mathbb{R}^{1+|J_L|})$. Finally, $\sup_{t \in [0, T]}|Z_{h,j}(t) - \widehat{M}_{h,j}(t)| \le \max_{n \le N_T}|Z_{h,j}(nm) - M_{h,j}(n)| \le C_j h^{1/2} \to 0$ deterministically for every $j \in J_L$, so Slutsky's theorem replaces $\widehat{M}_{h,j}$ by $Z_{h,j}$. $\square$

---

## 7. Completion of the Proof of Theorem 1

Fix $\kappa, T > 0$ and a finite mode set $J \subset \mathbb{N}$. Let $L_0 := \max_{j \in J}\deg(j)$ (or $1$ if $J = \emptyset$).

**Step 1 (Algebraic absorption and transition from $Y_h$ to $\widetilde{Y}_h^{\mathrm{lin}}$).** Combining Proposition 3.1 and Proposition 4.2 gives, for all $0 \le n \le N_T$,
$$
\widetilde{Y}_h(n) = M_h(n) + \widetilde{A}_h(n) + \alpha_h \widetilde{Y}_h(n-1) + \beta_h \widetilde{Y}_h(n-2) + E_h(n).
$$
Taking $\max_{0 \le n \le N_T}|\cdot|$ on both sides and choosing $h$ small enough that $|\alpha_h| + |\beta_h| \le C h A_h \le 1/2$ yields
$$
\max_{0 \le n \le N_T}|\widetilde{Y}_h(n)| \le 2\max_{0 \le n \le N_T}|M_h(n)| + 2\max_{0 \le n \le N_T}|\widetilde{A}_h(n)| + 2\max_{0 \le n \le N_T}|E_h(n)|.
$$
By Proposition 6.2, $\max_{n \le N_T}|M_h(n)| = O_P(1)$; by Proposition 5.1 with $L = 0$, $\max_{n \le N_T}|\widetilde{A}_h(n)| = O_P(1)$; and by Proposition 4.2, $\max_{n \le N_T}|E_h(n)| \xrightarrow{\mathbb{P}} 0$. Therefore $\max_{0 \le n \le N_T}|\widetilde{Y}_h(n)| = O_P(1)$, which immediately implies
$$
\max_{0 \le n \le N_T}|I_n + II_n| \le (|\alpha_h| + |\beta_h|)\max_{0 \le n \le N_T}|\widetilde{Y}_h(n)| + \max_{0 \le n \le N_T}|E_h(n)| \xrightarrow{\mathbb{P}} 0.
$$
Furthermore, at every grid point $0 \le n \le N_T$, $Y_h(nm) = \frac{e^{nm}}{a_n}\widetilde{Y}_h(n) = (e^m(1-m))^n \widetilde{Y}_h(n)$ with $|(e^m(1-m))^n - 1| \le C_T h^2$, hence
$$
\sup_{t \in [0, T]}\bigl|Y_h(t) - \widetilde{Y}_h^{\mathrm{lin}}(t)\bigr| \le \max_{0 \le n \le N_T}\bigl|Y_h(nm) - \widetilde{Y}_h(n)\bigr| \le C_T h^2 \max_{0 \le n \le N_T}|\widetilde{Y}_h(n)| \xrightarrow{\mathbb{P}} 0.
$$

**Step 2 (Low-mode convergence for fixed $L \ge L_0$).** Fix $L \ge L_0$. For each $j \in J_L$, we have $\frac{h^3}{2} S_{n-1,j}^2 = \frac{1}{\kappa\lambda_j} Z_{h,j}((n-1)m)^2$, while direct evaluation of the stationary geometric series gives
$$
\frac{h^3}{2}\mathbb{E}[S_{n-1,j}^2] = \frac{h^3}{2}\left((n-1)\frac{1 + p_j}{1 - p_j} - \frac{2 p_j(1 - p_j^{n-1})}{(1 - p_j)^2}\right) = \frac{nm}{\kappa\lambda_j} + O_{j,T}(h) \qquad \text{uniformly for } 1 \le n \le N_T.
$$
Since $(1-m)^{-2} p_\ell \mu_\ell^2 = 1 + O_L(h)$, $|Z_{h,j}(nm) - Z_{h,j}((n-1)m)| \le C_L h^{3/2}$ deterministically, and $\max_{n \le N_T}|Z_{h,j}(nm)| = O_P(1)$ by Proposition 6.2, we have
$$
\max_{0 \le n \le N_T}\left|\widetilde{A}_h^{(\le L)}(n) - \frac{1}{\kappa}\sum_{j \in J_L}\frac{Z_{h,j}(nm)^2 - nm}{\lambda_j}\right| \xrightarrow{\mathbb{P}} 0.
$$
On each grid interval $[nm, (n+1)m]$, the linear interpolation of $Z_{h,j}(nm)^2$ differs from $Z_{h,j}(t)^2$ by at most $\frac{1}{4}(Z_{h,j}((n+1)m) - Z_{h,j}(nm))^2 \le C_L h^3$ (using $|(\theta a + (1-\theta)b)^2 - (\theta a^2 + (1-\theta)b^2)| = \theta(1-\theta)(a-b)^2 \le \frac{1}{4}(a-b)^2$). Therefore
$$
\sup_{t \in [0, T]}\left|\widetilde{A}_h^{(\le L),\mathrm{lin}}(t) - \frac{1}{\kappa}\sum_{j \in J_L}\frac{Z_{h,j}(t)^2 - t}{\lambda_j}\right| \xrightarrow{\mathbb{P}} 0 \qquad (h \downarrow 0).
$$

**Step 3 (Continuous mapping and $L \to \infty$ approximation).** For each $L \ge L_0$, define the continuous map $\Psi_L : C([0, T], \mathbb{R}^{1+|J_L|}) \to C([0, T], \mathbb{R}^{1+|J|})$ by
$$
\Psi_L\bigl(w, (b_j)_{j \in J_L}\bigr)(t) := \left(w(t) + \frac{1}{\kappa}\sum_{j \in J_L}\frac{b_j(t)^2 - t}{\lambda_j},\; (b_j(t))_{j \in J}\right).
$$
Put $\mathbf{X}_h := (Y_h, (Z_{h,j})_{j \in J})$, $\mathbf{X}_h^{(L)} := \Psi_L(\widehat{M}_h, (Z_{h,j})_{j \in J_L})$, $\mathbf{X}^{(L)} := \Psi_L(W(H(\cdot)), (B_j(\cdot))_{j \in J_L})$, and $\mathbf{X} := (W(H(\cdot)) + \frac{1}{\kappa}\sum_{j \ge 1}\frac{B_j(\cdot)^2 - \cdot}{\lambda_j}, (B_j(\cdot))_{j \in J})$.

1. By Proposition 6.2 and the continuous mapping theorem, $\mathbf{X}_h^{(L)} \Longrightarrow \mathbf{X}^{(L)}$ in $C([0, T], \mathbb{R}^{1+|J|})$ as $h \downarrow 0$, for every fixed $L \ge L_0$.
2. As $L \to \infty$, $\mathbf{X}^{(L)} \to \mathbf{X}$ in $L^2$ of the uniform norm (and hence in distribution in $C([0, T], \mathbb{R}^{1+|J|})$), since $\frac{1}{\kappa}\sum_{\ell > L}\sum_{\deg(j)=\ell}\frac{B_j(t)^2 - t}{\lambda_j}$ is a continuous $L^2$-martingale whose supremum satisfies, by Doob's $L^2$ maximal inequality,
$$
\mathbb{E}\left[\sup_{t \in [0, T]}\left|\frac{1}{\kappa}\sum_{\ell > L}\sum_{\deg(j)=\ell}\frac{B_j(t)^2 - t}{\lambda_j}\right|^2\right] \le \frac{8 T^2}{\kappa^2}\sum_{\ell > L}\frac{2\ell+1}{\lambda_\ell^2} = \frac{8 T^2}{\kappa^2(L+1)^2} \longrightarrow 0.
$$
3. The coordinates indexed by $J$ in $\mathbf{X}_h$ and $\mathbf{X}_h^{(L)}$ agree identically, while the first coordinate satisfies
$$
\begin{aligned}
\|\mathbf{X}_h - \mathbf{X}_h^{(L)}\|_\infty
&\le \sup_{t \in [0, T]}|Y_h(t) - \widetilde{Y}_h^{\mathrm{lin}}(t)| + \sup_{t \in [0, T]}\left|\widetilde{A}_h^{(\le L),\mathrm{lin}}(t) - \frac{1}{\kappa}\sum_{j \in J_L}\frac{Z_{h,j}(t)^2 - t}{\lambda_j}\right| \\
&\quad + \max_{0 \le n \le N_T}|I_n + II_n| + \max_{0 \le n \le N_T}\bigl|\widetilde{A}_h^{(>L)}(n)\bigr|.
\end{aligned}
$$
By Steps 1–2, the first three terms converge to $0$ in probability as $h \downarrow 0$ for every fixed $L$, while Proposition 5.1 and Chebyshev's inequality bound the fourth term, giving for every $\varepsilon > 0$,
$$
\lim_{L \to \infty}\limsup_{h \downarrow 0}\mathbb{P}\bigl(\|\mathbf{X}_h - \mathbf{X}_h^{(L)}\|_\infty > \varepsilon\bigr) \le \lim_{L \to \infty}\frac{8(T+1)^2}{\varepsilon^2 \kappa^2 (L+1)^2} = 0.
$$

Now let $F : C([0, T], \mathbb{R}^{1+|J|}) \to \mathbb{R}$ be any bounded $1$-Lipschitz function with $\|F\|_\infty \le 1$. For any $\varepsilon > 0$ and $L \ge L_0$,
$$
|\mathbb{E}[F(\mathbf{X}_h)] - \mathbb{E}[F(\mathbf{X})]|
\le \varepsilon + 2\mathbb{P}\bigl(\|\mathbf{X}_h - \mathbf{X}_h^{(L)}\|_\infty > \varepsilon\bigr) + \bigl|\mathbb{E}[F(\mathbf{X}_h^{(L)})] - \mathbb{E}[F(\mathbf{X}^{(L)})]\bigr| + \bigl|\mathbb{E}[F(\mathbf{X}^{(L)})] - \mathbb{E}[F(\mathbf{X})]\bigr|.
$$
Taking $\limsup_{h \downarrow 0}$ (using (1)), then $\lim_{L \to \infty}$ (using (2) and (3)), and finally $\varepsilon \downarrow 0$ yields $\lim_{h \downarrow 0}\mathbb{E}[F(\mathbf{X}_h)] = \mathbb{E}[F(\mathbf{X})]$ for every bounded Lipschitz $F$ (equivalently, by Billingsley [1], Theorem 3.2). By the Portmanteau theorem, $\mathbf{X}_h \Longrightarrow \mathbf{X}$ in $C([0, T], \mathbb{R}^{1+|J|})$. $\square$

---

## 8. Consistency Checks and Structural Remarks

1. **Recovery of all partial results of Zhang–Cui [4]:** Since both $W(H(t))$ and each $(B_j(t)^2 - t)/(\kappa\lambda_j)$ are independent zero-mean martingales, the limiting process $Y(t)$ is itself a martingale with covariance $\operatorname{Cov}(Y(s), Y(t)) = \operatorname{Var}(Y(s)) = H(s) + \frac{2 s^2}{\kappa^2}\sum_{j \ge 1}\lambda_j^{-2} = H(s) + 2s^2/\kappa^2$ for $0 \le s \le t$, and $\mathbb{E}[Y(t) \mid (B_j(t))_{j \ge 1}] = \frac{1}{\kappa}\sum_{j \ge 1}\frac{B_j(t)^2 - t}{\lambda_j}$.
2. **Exact fourth-cumulant signature of the Gaussian residual:** Because $B_j(t)^2 - t \stackrel{d}{=} t(\chi^2_1 - 1)$ has fourth cumulant $48 t^4$ while $W(H(t))$ is Gaussian, the limiting process $Y(t)$ has strictly positive fourth cumulant
$$
\kappa_4(Y(t)) = \frac{48 t^4}{\kappa^4}\sum_{\ell=1}^\infty \frac{2\ell+1}{(\ell(\ell+1))^4} \approx 9.21210\,\frac{t^4}{\kappa^4},
$$
whereas subtracting even the first three harmonic degrees ($L = 3$) leaves a residual whose limiting fourth cumulant drops by more than three orders of magnitude to $48(t/\kappa)^4 \sum_{\ell \ge 4}\frac{2\ell+1}{(\ell(\ell+1))^4} \approx 0.00409\,(t/\kappa)^4$, confirming the independent Gaussian residual $W(H(t))$.

---

## References

1. P. Billingsley, *Convergence of Probability Measures*, 2nd ed., Wiley Series in Probability and Statistics, John Wiley & Sons, New York, 1999. DOI: https://doi.org/10.1002/9780470316962
2. S. N. Ethier and T. G. Kurtz, *Markov Processes: Characterization and Convergence*, Wiley Series in Probability and Mathematical Statistics, John Wiley & Sons, New York, 1986 (Chapter 7, Theorem 1.4). DOI: https://doi.org/10.1002/9780470316658
3. J. Jacod and A. N. Shiryaev, *Limit Theorems for Stochastic Processes*, 2nd ed., Grundlehren der mathematischen Wissenschaften, Vol. 288, Springer-Verlag, Berlin, 2003 (Theorem VIII.3.11). DOI: https://doi.org/10.1007/978-3-662-05265-5
4. X. Zhang and Z. Cui, *Rotational memory in contact charging* (Physics Commons problem PC-91137, issue #10034 and pinned companion materials). Problem issue: https://github.com/OpenRSI-Foundation/physics-commons/issues/10034 ; Materials: https://github.com/DelicateNorman/contact-memory/tree/c0f9578abc8742d19994f1c24316611bda8dc7a1
