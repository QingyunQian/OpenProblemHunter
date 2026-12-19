# Semiclassical Optimality of Positive-Density Lieb–Thirring Constants for $\gamma \ge 3/2$ (PC-002810)

## Summary of Results

We answer the main conjecture of Physics Commons problem **PC-002810** (Frank 2020, Sec. 5.11, `arXiv:2007.09326v1`) **affirmatively for all dimensions $d \ge 2$ and all $\gamma \ge 3/2$**, and simultaneously prove the sharp bound in dimension $d = 1$ for all $\gamma \ge 3/2$ with **zero logarithmic correction**. For $1 \le \gamma < 3/2$, we establish Aizenman–Lieb monotonicity, the zero-density lower bound $L'_{\gamma,d} \ge L_{\gamma,d}$, and the exact $d = 1$ breakdown threshold at $\gamma = 3/2$.

For $d \ge 1$, $\mu \ge 0$, $\gamma \ge 1$, $p = \gamma + d/2$, and real $V \in L^2(\mathbb{R}^d) \cap L^p(\mathbb{R}^d)$, define the convex relative potential density
$$f_p(\mu, v) \;\equiv\; (\mu - v)_+^p - \mu_+^p + p\,\mu_+^{p-1} v \;\ge\; 0,$$
and the semiclassical Lieb–Thirring constant
$$L^{\mathrm{cl}}_{\gamma,d} \;\equiv\; (2\pi)^{-d} \int_{|\xi| < 1} (1 - |\xi|^2)^\gamma\, d\xi \;=\; (4\pi)^{-d/2}\,\frac{\Gamma(\gamma + 1)}{\Gamma(\gamma + 1 + d/2)}.$$
Following Frank, Lewin, Lieb & Seiringer (FLLS 2013, `arXiv:1108.4246v2`), for $t \in \mathbb{R}$ the renormalized relative energy is
$$R_1(t, V) \;=\; \sup_{-\Pi_t^- \le Q \le 1 - \Pi_t^-} \left[-\operatorname{Tr}|H_0 - t|^{1/2}(Q^{++} - Q^{--})|H_0 - t|^{1/2} - \int_{\mathbb{R}^d} V\,\rho_Q\, dx\right] \;\ge\; 0,$$
where $H_0 = -\Delta$, $\Pi_t^- = \mathbf{1}_{(-\infty,t)}(H_0)$, and for $V \in L^1 \cap L^{1+d/2}$ ($d \ge 2$) equals the thermodynamic limit
$$R_1(t, V) = \lim_{L \to \infty} \left[\operatorname{Tr}_{L^2(\mathbb{T}_L^d)}(t - H_V^{(L)})_+ - \operatorname{Tr}_{L^2(\mathbb{T}_L^d)}(t - H_0^{(L)})_+ + \rho_0(t)\int_{\mathbb{T}_L^d} V\, dx\right]$$
with $\rho_0(t) = (2\pi)^{-d}\int_{|\xi|^2 < t} d\xi$ (note the minor typographical convention in the problem summary writing $|H_V - t|^{1/2}$ in place of $|H_0 - t|^{1/2}$ in FLLS's definition of $R_1$; both denote the same relative grand-canonical energy functional). For $\gamma > 1$,
$$R_\gamma(\mu, V) \;\equiv\; \gamma(\gamma - 1)\int_{-\infty}^\mu (\mu - t)^{\gamma - 2} R_1(t, V)\, dt \;=\; \operatorname{Tr}\!\left[(-\Delta + V - \mu)_-^\gamma - (-\Delta - \mu)_-^\gamma + \gamma(-\Delta - \mu)_-^{\gamma-1} V\right].$$

- **Theorem 1 (Sharp Semiclassical Constant for All $\gamma \ge 3/2$ and All $d \ge 1$).**
  For every $d \ge 1$, $\mu > 0$, $\gamma \ge 3/2$, and real $V \in L^2(\mathbb{R}^d) \cap L^{\gamma + d/2}(\mathbb{R}^d)$,
  $$R_\gamma(\mu, V) \;\le\; L^{\mathrm{cl}}_{\gamma,d} \int_{\mathbb{R}^d} \bigl[(\mu - V)_+^p - \mu^p + p\mu^{p-1} V\bigr]\, dx, \qquad p = \gamma + \frac{d}{2},$$
  and the sharp constant satisfies
  $$L'_{\gamma,d} \;=\; L^{\mathrm{cl}}_{\gamma,d}.$$
  In particular, the main question of PC-002810 is answered **YES** for all $d \ge 2, \gamma \ge 3/2$, and the same sharp bound holds in $d = 1$ for all $\gamma \ge 3/2$ without any logarithmic correction.

- **Theorem 2 (Structure for $1 \le \gamma < 3/2$ and Exact 1D Breakdown Threshold at $\gamma = 3/2$).**
  1. For every $d \ge 1$, the ratio $L'_{\gamma,d}/L^{\mathrm{cl}}_{\gamma,d}$ is non-increasing in $\gamma \ge 1$.
  2. For every $d \ge 1$ and $\gamma \ge 1$, $L'_{\gamma,d} \ge L_{\gamma,d} \ge L^{\mathrm{cl}}_{\gamma,d}$, where $L_{\gamma,d}$ is the sharp zero-density ($\mu = 0$) Lieb–Thirring constant. Hence determining $L'_{\gamma,d}$ for $1 \le \gamma < 3/2, d \ge 2$ subsumes the open zero-density Lieb–Thirring conjecture.
  3. In $d = 1$, the generalized Lindhard response ratio satisfies the exact identity
     $$\frac{\Phi_{\gamma,1}(2\sqrt{\mu}; \mu)}{\Phi_{\gamma,1}(0; \mu)} = \frac{1}{2(\gamma - 1)} \qquad (\gamma > 1),$$
     so for every $1 < \gamma < 3/2$,
     $$L'_{\gamma,1} \;\ge\; \frac{1}{2(\gamma - 1)}\, L^{\mathrm{cl}}_{\gamma,1} \;>\; L^{\mathrm{cl}}_{\gamma,1},$$
     showing $\gamma = 3/2$ is the exact semiclassical optimality threshold in $d = 1$ (where moreover $\Phi_{3/2,1}(k;\mu)/\Phi_{3/2,1}(0;\mu) = 1 - \sqrt{(1 - 4\mu/k^2)_+} \equiv 1$ on $[0, 2\sqrt{\mu}]$). In $d \ge 2$, $\Phi_{\gamma,d}(k;\mu) \le \Phi_{\gamma,d}(0;\mu)$ for all $k \ge 0$ and $\gamma \ge 1$.

---

## 1. Proof of Theorem 1

The proof combines four steps: (1) a positive-density Aizenman–Lieb lifting lemma reducing all $\gamma \ge 3/2$ to $\gamma = 3/2$; (2) a non-commutative matrix truncation lemma reducing arbitrary Hermitian matrix potentials to $M(x) \le \mu I$; (3) a multi-channel positive-density Buslaev–Faddeev–Zakharov (BFZ) trace formula yielding the master matrix inequality in $d = 1$ at $\gamma = 3/2$; and (4) Laptev–Weidl dimension induction ($d - 1 \to d$) with rigorous $M \to \infty$ Galerkin and $L \to \infty$ torus limits, followed by $L^2 \cap L^p$ density extension and a matching lower bound.

### Lemma 1 (Positive-Density Aizenman–Lieb Lifting)

*Let $d \ge 1$ and $\gamma > \gamma_0 \ge 1$. Suppose that for all $t > 0$ and a given real $V \in L^2(\mathbb{R}^d) \cap L^{\gamma + d/2}(\mathbb{R}^d)$, $R_{\gamma_0}(t, V) \le C\, L^{\mathrm{cl}}_{\gamma_0, d}\int_{\mathbb{R}^d} f_{p_0}(t, V)\, dx$ ($p_0 = \gamma_0 + d/2$). Suppose also that $L_{\gamma_0, d} \le C\, L^{\mathrm{cl}}_{\gamma_0, d}$ for $t \le 0$. Then for every $\mu > 0$,*
$$R_\gamma(\mu, V) \;\le\; C\, L^{\mathrm{cl}}_{\gamma, d}\int_{\mathbb{R}^d} f_p(\mu, V)\, dx, \qquad p = \gamma + \frac{d}{2}.$$
*In particular, $L'_{\gamma, d} / L^{\mathrm{cl}}_{\gamma, d}$ is non-increasing in $\gamma \ge 1$, and proving $L'_{3/2, d} \le L^{\mathrm{cl}}_{3/2, d}$ proves $L'_{\gamma, d} \le L^{\mathrm{cl}}_{\gamma, d}$ for all $\gamma \ge 3/2$ (since $L_{3/2, d} = L^{\mathrm{cl}}_{3/2, d}$ by Laptev–Weidl 2000).*

**Proof.** By the semigroup property of Riemann–Liouville fractional integrals (Fubini's theorem on $t \le s \le \mu$),
$$R_\gamma(\mu, V) = \frac{\Gamma(\gamma + 1)}{\Gamma(\gamma_0 + 1)\,\Gamma(\gamma - \gamma_0)} \int_{-\infty}^\mu (\mu - t)^{\gamma - \gamma_0 - 1} R_{\gamma_0}(t, V)\, dt.$$
For $t \le 0$, $P_0(t) = 0$ and the linear subtraction vanishes, so $R_{\gamma_0}(t, V) = \operatorname{Tr}(t - H_V)_+^{\gamma_0} \le L_{\gamma_0, d}\int (t - V)_+^{p_0}\, dx \le C\, L^{\mathrm{cl}}_{\gamma_0, d}\int f_{p_0}(t, V)\, dx$ (since $t_+ = 0$). Combining with the hypothesis for $0 < t \le \mu$ gives
$$R_\gamma(\mu, V) \le C\, L^{\mathrm{cl}}_{\gamma_0, d}\,\frac{\Gamma(\gamma+1)}{\Gamma(\gamma_0+1)\,\Gamma(\gamma-\gamma_0)} \int_{\mathbb{R}^d} \left[\int_{-\infty}^\mu (\mu - t)^{\gamma-\gamma_0-1} f_{p_0}(t, V(x))\, dt\right] dx.$$
We evaluate each of the three terms of $f_{p_0}(t, v) = (t - v)_+^{p_0} - t_+^{p_0} + p_0 t_+^{p_0 - 1} v$ using the Beta function $B(a, b) = \int_0^1 (1-u)^{a-1} u^{b-1}\, du = \Gamma(a)\Gamma(b)/\Gamma(a+b)$:
1. For any $a \in \mathbb{R}$,
   $$\int_{-\infty}^\mu (\mu - t)^{\gamma-\gamma_0-1}(t - a)_+^{p_0}\, dt = B(\gamma - \gamma_0, p_0 + 1)\,(\mu - a)_+^p.$$
2. Setting $a = 0$ gives the second term $-B(\gamma - \gamma_0, p_0 + 1)\,\mu_+^p$.
3. For the linear subtraction term,
   $$p_0 \int_0^\mu (\mu - t)^{\gamma-\gamma_0-1} t^{p_0 - 1}\, dt = p_0 B(\gamma - \gamma_0, p_0)\,\mu_+^{p-1} = p\, B(\gamma - \gamma_0, p_0 + 1)\,\mu_+^{p-1},$$
   since $p_0 \Gamma(p_0)/\Gamma(\gamma - \gamma_0 + p_0) = \Gamma(p_0 + 1)/\Gamma(p) = p\,\Gamma(p_0 + 1)/\Gamma(p + 1)$.

Multiplying the common factor $B(\gamma - \gamma_0, p_0 + 1)$ by the prefactor yields
$$\frac{\Gamma(\gamma+1)}{\Gamma(\gamma_0+1)\,\Gamma(\gamma-\gamma_0)} \cdot \frac{\Gamma(\gamma-\gamma_0)\,\Gamma(p_0+1)}{\Gamma(p+1)} \cdot (4\pi)^{-d/2}\frac{\Gamma(\gamma_0+1)}{\Gamma(p_0+1)} = (4\pi)^{-d/2}\frac{\Gamma(\gamma+1)}{\Gamma(p+1)} = L^{\mathrm{cl}}_{\gamma,d}.$$
(All three term identities are verified symbolically in Suite 1 of `verify_all.py`.) $\square$

---

### Lemma 2 (Non-Commutative Matrix Truncation Lemma)

*Let $N \ge 1$, $\mu > 0$, $A_0 = \operatorname{diag}(e_1, \dots, e_N)$ be a real diagonal $N \times N$ matrix, and $W \in C_c^\infty(\mathbb{R}; \mathrm{Herm}(\mathbb{C}^N))$. Set $M(x) = A_0 + W(x)$ and define the truncated Hermitian matrices*
$$\widetilde{A}_0 \;\equiv\; \mu I - (\mu I - A_0)_+ \;\le\; \mu I, \qquad \widetilde{M}(x) \;\equiv\; \mu I - (\mu I - M(x))_+ \;\le\; \mu I, \qquad \widetilde{W}(x) \;\equiv\; \widetilde{M}(x) - \widetilde{A}_0.$$
*Write $H_0 = -\partial_x^2 + A_0$, $H = -\partial_x^2 + M$, $\widetilde{H}_0 = -\partial_x^2 + \widetilde{A}_0$, $\widetilde{H} = -\partial_x^2 + \widetilde{M}$. Then:*
1. *(Spectral invariance below $\mu$): For every $t \le \mu$, $P_{H_0}(t) \equiv P_{\widetilde{H}_0}(t)$ and $(t - H_0)_+ \equiv (t - \widetilde{H}_0)_+$.*
2. *(Variational truncation bound):*
   $$R_{3/2}^{\mathrm{mat}}(\mu; A_0, W) \;\le\; R_{3/2}^{\mathrm{mat}}(\mu; \widetilde{A}_0, \widetilde{W}) + \frac{3}{8}\int_{\mathbb{R}} \operatorname{Tr}\!\bigl[(\mu I - A_0)_+(M(x) - \mu I)_+\bigr]\, dx.$$
3. *(Exact non-commutative trace identity): Pointwise for every $x \in \mathbb{R}$,*
   $$\operatorname{Tr}\!\bigl[\widetilde{W}^2 + 2(\mu I - A_0)_+(M - \mu I)_+\bigr] \;=\; \operatorname{Tr}\!\bigl[(\mu I - M)_+^2 - (\mu I - A_0)_+^2 + 2(\mu I - A_0)_+ W\bigr].$$

**Proof.**  
(1) Since $\widetilde{e}_j = \min(e_j, \mu)$, any channel with $e_j > \mu$ has $\widetilde{e}_j = \mu$ and contributes zero spectral projection on $(-\infty, t)$ for all $t \le \mu$; all channels with $e_j \le \mu$ are unchanged.

(2) Since $M(x) = \widetilde{M}(x) + (M(x) - \mu I)_+ \ge \widetilde{M}(x)$, we have $H \ge \widetilde{H}$ as self-adjoint operators, so by monotonicity of Riesz means (variational principle), $\operatorname{Tr}[(t - H)_+ - (t - \widetilde{H})_+] \le 0$ for all $t \le \mu$. Using (1) and noting $W - \widetilde{W} = (M - \mu I)_+ - (A_0 - \mu I)_+$ with $P_{H_0}(t)(A_0 - \mu I)_+ = 0$ for $t \le \mu$, we obtain
$$R_1^{\mathrm{mat}}(t; A_0, W) \;\le\; R_1^{\mathrm{mat}}(t; \widetilde{A}_0, \widetilde{W}) + \int_{\mathbb{R}} \operatorname{Tr}\!\bigl[\rho_{H_0, t}^{\mathrm{diag}}(M(x) - \mu I)_+\bigr]\, dx,$$
where the $j$-th diagonal entry of $\rho_{H_0, t}^{\mathrm{diag}}$ is $\frac{1}{\pi}(t - e_j)_+^{1/2}$ (since $(2\pi)^{-1}\int_{p^2 + e_j < t} dp = \pi^{-1}(t - e_j)_+^{1/2}$). Integrating against $\frac{3}{2}\cdot\frac{1}{2}(\mu - t)^{-1/2}\, dt$ over $(-\infty, \mu)$ gives, for each channel $e_j < \mu$,
$$\frac{3}{4\pi}\int_{e_j}^\mu (\mu - t)^{-1/2}(t - e_j)^{1/2}\, dt = \frac{3}{4\pi}(\mu - e_j)\, B\!\left(\frac{1}{2}, \frac{3}{2}\right) = \frac{3}{4\pi}(\mu - e_j)\,\frac{\pi}{2} = \frac{3}{8}(\mu - e_j),$$
and $0$ for $e_j \ge \mu$. This gives (2).

(3) Write $A_+ = (\mu I - A_0)_+$, $M_+ = (\mu I - M)_+$, and $M_- = (M - \mu I)_+$, so $M - \mu I = M_- - M_+$ with $M_+ M_- = 0$. Since $\widetilde{W} = \widetilde{M} - \widetilde{A}_0 = A_+ - M_+$, expanding by cyclicity of the trace gives
$$\operatorname{Tr}(\widetilde{W}^2) = \operatorname{Tr}(A_+^2 - 2 A_+ M_+ + M_+^2).$$
Adding $2\operatorname{Tr}(A_+ M_-)$ yields
$$\operatorname{Tr}(\widetilde{W}^2 + 2 A_+ M_-) = \operatorname{Tr}\!\bigl(M_+^2 - A_+^2 + 2 A_+(A_+ - M_+ + M_-)\bigr) = \operatorname{Tr}\!\bigl(M_+^2 - A_+^2 + 2 A_+(M - \widetilde{A}_0)\bigr).$$
Finally, $A_+(A_0 - \widetilde{A}_0) = A_+(A_0 - \mu I)_+ = 0$, so $A_+(M - \widetilde{A}_0) = A_+(M - A_0) = A_+ W$. This proves (3) for arbitrary non-commuting Hermitian matrices. (Verified symbolically for all 9 eigenvalue-sign sectors of general complex $2 \times 2$ Hermitian matrices in Suite 1, and numerically to $8.9\times 10^{-16}$ on non-commuting $3\times 3$ matrices in Suite 5.) $\square$

---

### Lemma 3 (Multi-Channel Positive-Density Buslaev–Faddeev–Zakharov Trace Formula)

*Let $N \ge 1$, $\mu > 0$, $\widetilde{A}_0 = \operatorname{diag}(\widetilde{e}_1, \dots, \widetilde{e}_N) \le \mu I$, and $\widetilde{W} \in C_c^\infty([-R, R]; \mathrm{Herm}(\mathbb{C}^N))$. Let $H_0 = -\partial_x^2 + \widetilde{A}_0$, $H = H_0 + \widetilde{W}$, and for $z \in \mathbb{C}_+$ set $k_j(z) = \sqrt{z - \widetilde{e}_j}$ ($\operatorname{Im} k_j > 0$), $K(z) = \operatorname{diag}(k_1(z), \dots, k_N(z))$. Let $F_+(x, z)$ be the $N \times N$ matrix Jost solution of $(-d^2/dx^2 + \widetilde{A}_0 + \widetilde{W}(x) - z)F_+ = 0$ with $F_+(x, z) = e^{i K x}$ for $x \ge R$, written for $x \le -R$ as $F_+(x, z) = e^{i K x} A(z) + e^{-i K x} B(z)$. Then:*
1. *(Multi-channel Jost–Pais identity): The modified Fredholm determinant $D(z) \equiv \det(I + \widetilde{W} G_0(z))$ (where $G_0(x, y; z) = \frac{i}{2} K^{-1} e^{i K |x-y|}$) satisfies $D(z) \equiv \det A(z)$ on $\mathbb{C}_+$, and extends continuously to $\overline{\mathbb{C}_+} \setminus \{\widetilde{e}_1, \dots, \widetilde{e}_N\}$.*
2. *(Wronskian flux conservation): For every real $\lambda > \mu \ge \max_j \widetilde{e}_j$, $A(\lambda)^* K(\lambda) A(\lambda) - B(\lambda)^* K(\lambda) B(\lambda) = K(\lambda)$, whence $|\det A(\lambda)| \ge 1$.*
3. *(Exact trace formula):*
   $$R_{3/2}^{\mathrm{mat}}(\mu; \widetilde{A}_0, \widetilde{W}) + \frac{3}{2\pi}\int_\mu^\infty \sqrt{\lambda - \mu}\,\log|\det A(\lambda)|\, d\lambda \;=\; \frac{3}{16}\int_{\mathbb{R}} \operatorname{Tr}\!\bigl(\widetilde{W}(x)^2\bigr)\, dx.$$
4. *(Master Matrix Inequality): Dropping the nonnegative reflection integral and extending by $L^2$-mollification $\widetilde{W}_\eta \to \widetilde{W}$ and Fatou's lemma yields, for every $A_0 = \operatorname{diag}(e_1, \dots, e_N)$ and every $W \in L^2 \cap L^\infty(\mathbb{R}; \mathrm{Herm}(\mathbb{C}^N))$ (in particular $W \in C_c^\infty$),*
   $$R_{3/2}^{\mathrm{mat}}(\mu; A_0, W) \;\le\; \frac{3}{16}\int_{\mathbb{R}} \operatorname{Tr}\!\bigl[(\mu I - A_0 - W(x))_+^2 - (\mu I - A_0)_+^2 + 2(\mu I - A_0)_+ W(x)\bigr]\, dx.$$

**Proof.**  
(1) **Jost–Pais identity (6-line Volterra–Sylvester proof).** Since $F_+'' + K^2 F_+ = \widetilde{W} F_+$ with $F_+(x, z) = e^{iKx}$ for $x \ge R$, the Jost solution satisfies the Volterra equation
$$F_+(x, z) = e^{i K x} + \int_x^R K^{-1}\sin\bigl(K(y - x)\bigr)\,\widetilde{W}(y)\, F_+(y, z)\, dy,$$
whose coefficient for $x \le -R$ is $A(z) = I + \frac{i}{2} K^{-1}\int_{-R}^R e^{-i K y}\,\widetilde{W}(y)\, F_+(y, z)\, dy$ (since $K^{-1}\sin(K(y-x)) = \frac{i}{2}K^{-1}(e^{iK(x-y)} - e^{-iK(x-y)})$). Meanwhile, the free resolvent kernel $G_0(x, y; z) = \frac{i}{2} K^{-1} e^{i K |x-y|}$ satisfies the exact pointwise decomposition
$$G_0(x, y; z) = \frac{i}{2} K^{-1} e^{i K x}\, e^{-i K y} - \mathbf{1}_{y > x}\, K^{-1}\sin\bigl(K(y - x)\bigr) \qquad \forall\, x, y \in [-R, R].$$
Hence on $L^2([-R, R]; \mathbb{C}^N)$, $I + G_0(z)\widetilde{W} = T_V + \mathcal{F}$, where $(T_V u)(x) = u(x) - \int_x^R K^{-1}\sin(K(y-x))\widetilde{W}(y)u(y)\, dy$ is an invertible Volterra operator with $\det T_V = 1$ (since $T_V - I$ is quasinilpotent Hilbert–Schmidt) and $T_V^{-1} e^{iK\cdot} = F_+(\cdot, z)$, while $(\mathcal{F} u)(x) = e^{iKx}\cdot \frac{i}{2}K^{-1}\int_{-R}^R e^{-iKy}\widetilde{W}(y)u(y)\, dy$ has rank at most $N$. By Sylvester's determinant identity,
$$\det\bigl(I + \widetilde{W} G_0(z)\bigr) = \det\bigl(I + G_0(z)\widetilde{W}\bigr) = \det(T_V)\det\bigl(I + T_V^{-1}\mathcal{F}\bigr) = \det\!\left(I + \frac{i}{2}K^{-1}\int_{-R}^R e^{-iKy}\widetilde{W}(y)\,F_+(y, z)\, dy\right) = \det A(z).$$
(Note that $e^{iKx}$ and $e^{-iKy}$ are diagonal and commute with $K^{-1}$, so the $N \times N$ determinant is exact even when $\widetilde{W}(x)$ is non-commuting. Verified numerically to $O(h^6)$ relative error $6.21\times 10^{-9}$ and $6.40\times 10^{-9}$ in Suite 3.)

(2) **Wronskian flux conservation.** For real $\lambda > \mu \ge \max_j \widetilde{e}_j$, $K(\lambda) = K(\lambda)^*$ is real, positive, and invertible, and $\widetilde{A}_0 + \widetilde{W}(x) - \lambda I$ is Hermitian. Hence the matrix Wronskian $W(F_+, F_+) \equiv F_+^* F_+' - (F_+')^* F_+$ is independent of $x$. Evaluating at $x \ge R$ yields $2i K$; evaluating at $x \le -R$ yields $2i(A^* K A - B^* K B)$. Thus $A^* K A - B^* K B = K$, so $K^{-1/2} A^* K A K^{-1/2} = I + (K^{1/2} B K^{-1/2})^*(K^{1/2} B K^{-1/2}) \ge I$. Taking determinants gives $|\det A(\lambda)|^2 \ge 1$. (Verified numerically to Wronskian error $\le 2.22\times 10^{-14}$ in Suite 3.)

(3) **Uniform large-$|z|$ Born asymptotics and Cauchy contour integral.** Since $G_0(z)$ is smooth on the diagonal with $\| \widetilde{W} G_0(z) \|_{\mathfrak{S}_2} \le C |z|^{-1/2}$ uniformly on $\overline{\mathbb{C}_+} \cap \{|z| \ge \mu + 1\}$ (because $|\widetilde{W}(x) e^{i k_j |x-y|} / (2 k_j)|$ has $L^2$-norm $O(|z|^{-1/2})$), for sufficiently large $|z|$ the Fredholm log-determinant expands in the absolutely convergent series
$$\log D(z) = \sum_{n=1}^\infty \frac{(-1)^{n-1}}{n}\operatorname{Tr}\bigl[(\widetilde{W} G_0(z))^n\bigr].$$
- **$n = 1$:** $\operatorname{Tr}(\widetilde{W} G_0(z)) = \sum_{j=1}^N \frac{i}{2 k_j(z)}\int_{\mathbb{R}} \widetilde{W}_{jj}(x)\, dx = \sum_{j=1}^N \frac{1}{2(\widetilde{e}_j - z)^{1/2}}\int_{\mathbb{R}} \widetilde{W}_{jj}(x)\, dx$. Multiplying by $(\mu - z)^{1/2}$ gives
  $$(\mu - z)^{1/2}\operatorname{Tr}(\widetilde{W} G_0(z)) = \frac{1}{2}\operatorname{Tr}\!\left(\int_{\mathbb{R}} \widetilde{W}\, dx\right) - \frac{1}{4z}\int_{\mathbb{R}} \operatorname{Tr}\!\bigl((\mu I - \widetilde{A}_0)\widetilde{W}\bigr)\, dx + O(|z|^{-2}).$$
- **$n = 2$:** Writing $e^{i(k_j+k_l)|x-y|} = \frac{\operatorname{sgn}(x-y)}{i(k_j+k_l)}\partial_x e^{i(k_j+k_l)|x-y|}$ and integrating by parts in $x$ across the diagonal $x = y$ (jump $-2$, using $\widetilde{W} \in C_c^\infty$) gives
  $$-\frac{1}{2}\operatorname{Tr}\bigl[(\widetilde{W} G_0)^2\bigr] = \frac{1}{8}\sum_{j,l}\frac{2i}{k_j k_l(k_j + k_l)}\int_{\mathbb{R}} |\widetilde{W}_{jl}(y)|^2\, dy + O(|z|^{-5/2}) = -\frac{1}{8}(-z)^{-3/2}\int_{\mathbb{R}} \operatorname{Tr}(\widetilde{W}^2)\, dx + O(|z|^{-5/2}),$$
  where $(-z)^{1/2} = -i z^{1/2}$ on $\mathbb{C}_+$. Multiplying by $(\mu - z)^{1/2}$ gives $+\frac{1}{8z}\int_{\mathbb{R}}\operatorname{Tr}(\widetilde{W}^2)\, dx + O(|z|^{-2})$.
- **$n = 3$:** Repeating the simplex integration by parts over the three ordered variables yields $O(|z|^{-5/2})$, so $(\mu - z)^{1/2}\operatorname{Tr}[(\widetilde{W} G_0)^3] = O(|z|^{-2})$.
- **$n \ge 4$:** Using $\|\widetilde{W} G_0(z)\|_{\mathfrak{S}_2} \le C |z|^{-1/2}$ gives $\sum_{n \ge 4} \frac{1}{n}|\operatorname{Tr}[(\widetilde{W} G_0)^n]| \le C' |z|^{-2}$, hence $O(|z|^{-3/2})$ after multiplying by $(\mu - z)^{1/2}$.

Now choose the analytic branch of $(\mu - z)^{1/2}$ on $\mathbb{C}_+$ that is positive for $z < \mu$ and equals $-i\sqrt{\lambda - \mu}$ for $z = \lambda + i0^+$ ($\lambda > \mu$). Because $H$ is self-adjoint, $D(z)$ is holomorphic and **zero-free** on $\mathbb{C}_+$, so $(\mu - z)^{1/2}\log D(z)$ is holomorphic on $\mathbb{C}_+$ (with $\log D(z) \to 0$ as $\operatorname{Re} z \to -\infty$). Apply Cauchy's theorem to the closed contour consisting of the horizontal line segment $[\mu - \Lambda + i\epsilon,\, \mu + \Lambda + i\epsilon]$ ($\epsilon > 0$) and the upper semicircle $C_\Lambda$ of radius $\Lambda$ centered at $\mu + i\epsilon$. Taking $-\frac{3}{2\pi}\operatorname{Im}(\cdot)$ and sending $\Lambda \to \infty$ (where $\int_{C_\Lambda} \frac{dz}{z} = i\pi$, yielding $-\frac{3}{2\pi}\cdot\pi(-\frac{1}{4}\operatorname{Tr}[(\mu I - \widetilde{A}_0)\widetilde{W}] + \frac{1}{8}\operatorname{Tr}[\widetilde{W}^2])$ from the arc) gives for every $\epsilon > 0$:
$$-\frac{3}{2\pi}\int_{\mathbb{R}} \operatorname{Im}\!\bigl[(\mu - \lambda - i\epsilon)^{1/2}\log D(\lambda + i\epsilon)\bigr]\, d\lambda + \frac{3}{8}\int_{\mathbb{R}} \operatorname{Tr}\!\bigl((\mu I - \widetilde{A}_0)\widetilde{W}\bigr)\, dx = \frac{3}{16}\int_{\mathbb{R}} \operatorname{Tr}(\widetilde{W}^2)\, dx.$$
Letting $\epsilon \to 0^+$: near any threshold $\widetilde{e}_j \le \mu$ (including the critical case $\widetilde{e}_j = \mu$), $|(\mu - z)^{1/2}\log D(z)| = O(|z - \mu|^{1/2}|\log|z - \mu||)$ near $\mu$ and integrable near $\widetilde{e}_j < \mu$ (since $|D(z)|^{-1} = O(|z - \widetilde{e}_j|^{1/2})$ at worst at a zero-energy resonance). On $(-\infty, \mu)$, $\operatorname{Im}\log D(\lambda + i0^+) = \pi\xi(\lambda)$ (Krein's spectral shift function), so the $(-\infty, \mu)$ integral plus the linear subtraction equals $R_{3/2}^{\mathrm{mat}}(\mu; \widetilde{A}_0, \widetilde{W})$. On $(\mu, \infty)$, $-\frac{3}{2\pi}\operatorname{Im}[-i\sqrt{\lambda-\mu}\log D(\lambda+i0^+)] = +\frac{3}{2\pi}\sqrt{\lambda-\mu}\log|\det A(\lambda)| \ge 0$. This yields (3). (Verified in Suite 4 for both sub-threshold `e=[0, 0.6]` and critical `e=[0, 1.0]` channels: loop closure error $\le 4.63\times 10^{-9}$, exact continuum BFZ identity error $\le 3.38\times 10^{-7}$.)

(4) Combining Lemma 2(2), (3) (dropping the nonnegative reflection integral), and Lemma 2(3) establishes the Master Matrix Inequality for all $W \in C_c^\infty(\mathbb{R}; \mathrm{Herm}(\mathbb{C}^N))$. For general $W \in L^2 \cap L^\infty$ (in particular $\widetilde{W}$ arising from truncating $M = A_0 + W$ with $W \in C_c^\infty$, which is Lipschitz and compactly supported!), mollify $\widetilde{W}_\eta = \rho_\eta * \widetilde{W} \in C_c^\infty$ so $\widetilde{W}_\eta \to \widetilde{W}$ in $L^2(\mathbb{R}; \mathrm{Herm}(\mathbb{C}^N))$; the RHS converges directly while the LHS is lower semicontinuous by Fatou / variational characterization. In particular, setting $N = 1, A_0 = 0$ proves the $d = 1, \gamma = 3/2$ base case $L'_{3/2, 1} \le \frac{3}{16} = L^{\mathrm{cl}}_{3/2, 1}$. $\square$

---

### Completion of Theorem 1: Laptev–Weidl Dimension Induction ($d - 1 \to d$)

We prove $L'_{3/2, d} \le L^{\mathrm{cl}}_{3/2, d}$ for all $d \ge 1$ by induction on $d$. The base case $d = 1$ is Lemma 3(4) with $N = 1, A_0 = 0$.

Assume for $k = d - 1 \ge 1$ that $L'_{3/2, k} \le L^{\mathrm{cl}}_{3/2, k}$; by Lemma 1 (since $L_{3/2, k} = L^{\mathrm{cl}}_{3/2, k}$ by Laptev–Weidl 2000), we immediately have
$$L'_{2, d-1} \;\le\; L^{\mathrm{cl}}_{2, d-1}.$$

**Step A (Periodic transverse torus $\mathbb{T}_L^{d-1}$ and Galerkin limit $M \to \infty$).**  
Fix $V \in C_c^\infty((-R, R)^d)$ and $L > 4R$. Consider $H_V^{(L)} = -\partial_{x_1}^2 - \Delta_{\mathbb{T}_L^{d-1}} + V(x_1, x')$ on $L^2(\mathbb{R} \times \mathbb{T}_L^{d-1})$. For each $M > \mu$, let $P_M$ be the orthogonal projection onto the finite-dimensional span of all eigenfunctions of $-\Delta_{\mathbb{T}_L^{d-1}}$ with eigenvalues $e_j \le M$, and put $A_0^{(M)} = P_M(-\Delta_{\mathbb{T}_L^{d-1}})P_M$, $W^{(M)}(x_1) = P_M V(x_1, \cdot) P_M$. Applying Lemma 3(4) to $H_V^{(L, M)} = -\partial_{x_1}^2 + A_0^{(M)} + W^{(M)}(x_1)$ gives
$$R_{3/2, \mathbb{R}\times\mathbb{T}_L^{d-1}}(\mu, W^{(M)}) \;\le\; \frac{3}{16}\int_{-R}^R \operatorname{Tr}_{P_M}\!\Bigl[\bigl(\mu - P_M H_{x_1}^{(L)} P_M\bigr)_+^2 - \bigl(\mu - A_0^{(M)}\bigr)_+^2 + 2\bigl(\mu - A_0^{(M)}\bigr)_+ W^{(M)}(x_1)\Bigr]\, dx_1,$$
where $H_{x_1}^{(L)} = -\Delta_{\mathbb{T}_L^{d-1}} + V(x_1, \cdot)$. Since $M > \mu$, $(\mu - A_0^{(M)})_+ = (\mu + \Delta_{\mathbb{T}_L^{d-1}})_+$ is independent of $M$, and $\operatorname{Tr}[(\mu - A_0^{(M)})_+ W^{(M)}(x_1)] = \operatorname{Tr}[(\mu + \Delta_{\mathbb{T}_L^{d-1}})_+ V(x_1, \cdot)]$ is independent of $M$. On the RHS, by Rayleigh–Ritz (operator monotonicity / convexity of $t \mapsto (\mu - t)_+^2$ under compression $P_M$), $\operatorname{Tr}_{P_M}[(\mu - P_M H_{x_1}^{(L)} P_M)_+^2] \le \operatorname{Tr}_{L^2(\mathbb{T}_L^{d-1})}[(\mu - H_{x_1}^{(L)})_+^2]$ for every $M > \mu$. On the LHS, for any smooth finite-rank trial state $Q$ supported in the range of $P_{M_0}$ ($M_0 > \mu$), the variational functional converges directly as $M \to \infty$, yielding
$$R_{3/2, \mathbb{R}\times\mathbb{T}_L^{d-1}}(\mu, V) \;\le\; \frac{3}{16}\int_{-R}^R R_{2, \mathbb{T}_L^{d-1}}\bigl(\mu, V(x_1, \cdot)\bigr)\, dx_1. \tag{1}$$

**Step B (Thermodynamic limit $L \to \infty$).**  
- *Lower bound on the LHS of (1):* Fix any smooth finite-rank admissible operator $Q$ on $L^2(\mathbb{R}^d)$ with $-\Pi_\mu^- \le Q \le 1 - \Pi_\mu^-$. Following FLLS (2013, Theorem 5.3), periodize its orthonormal rank components onto $\mathbb{R} \times \mathbb{T}_L^{d-1}$ with smooth Fourier cutoff (staying strictly inside the spectral subspaces of $-\Delta_L - \mu$) and orthonormalize to obtain admissible $Q_L$ whose relative energy converges to that of $Q$. By the variational principle for $R_{3/2}$, $\liminf_{L\to\infty} R_{3/2, \mathbb{R}\times\mathbb{T}_L^{d-1}}(\mu, V) \ge R_{3/2}(\mu, V)$.
- *Upper bound on the RHS of (1):* Let $k = d - 1 \ge 1$ and $B = 2\|V\|_\infty + 2$, so $\frac{1}{2}(H_0^{(L)} + B) \le H_{x_1}^{(L)} + B \le \frac{3}{2}(H_0^{(L)} + B)$ and $H_0^{(L)} + B \ge 2$. For any $\delta \in (0, 1)$, let $\rho_\delta \in C_c^\infty((0, \delta))$ be a nonnegative mollifier with $\int\rho_\delta = 1$, and define
  $$g_\delta(\lambda) \;\equiv\; \int_0^\delta \rho_\delta(\eta)\,(\mu + \eta - \lambda)_+^2\, d\eta \;\in\; C^\infty(\mathbb{R}).$$
  Then $h_\delta(\lambda) \equiv g_\delta(\lambda) - (\mu - \lambda)_+^2$ is $C^1$ and **convex** on $\mathbb{R}$ (with $h_\delta''(\lambda) = 2\int_{\lambda-\mu}^\delta \rho_\delta(\eta)\, d\eta \ge 0$ on $(\mu, \mu+\delta)$ and $0$ elsewhere). By the Klein / Peierls–Bogoliubov inequality,
  $$R_{2, \mathbb{T}_L^k}\bigl(\mu, V(x_1, \cdot)\bigr) \;\le\; \operatorname{Tr}_{L^2(\mathbb{T}_L^k)}\!\bigl[g_\delta(H_{x_1}^{(L)}) - g_\delta(H_0^{(L)}) - g_\delta'(H_0^{(L)}) V(x_1, \cdot)\bigr].$$
  Set $\tilde{g}_\delta(u) = g_\delta(u^2 - B)$ (even, $C_c^\infty(\mathbb{R})$) and split $\tilde{g}_\delta = \phi_L + \psi_L$ via the Fourier representation
  $$\phi_L(u) = \frac{1}{\pi}\int_0^\infty \chi\!\left(\frac{4\tau}{L}\right)\widehat{\tilde{g}_\delta}(\tau)\cos(\tau u)\, d\tau, \qquad \psi_L(u) = \frac{1}{\pi}\int_0^\infty \left[1 - \chi\!\left(\frac{4\tau}{L}\right)\right]\widehat{\tilde{g}_\delta}(\tau)\cos(\tau u)\, d\tau,$$
  where $\chi \in C_c^\infty((-1, 1))$ satisfies $\chi \equiv 1$ on $[-1/2, 1/2]$.
  1. For $|\tau| < L/4$, by exact **finite speed of propagation** (speed $1$) of the wave equation $(\partial_\tau^2 - \Delta + V + B)u = 0$ and $L > 4R$, the diagonal kernels of $\cos(\tau\sqrt{H_{x_1}^{(L)}+B}) - \cos(\tau\sqrt{H_0^{(L)}+B})$ and $\cos(\tau\sqrt{H_{x_1}+B}) - \cos(\tau\sqrt{H_0+B})$ coincide identically, so $\operatorname{Tr}_{\mathbb{T}_L^k}[\phi_L(\sqrt{H_{x_1}^{(L)}+B}) - \phi_L(\sqrt{H_0^{(L)}+B})] = \operatorname{Tr}_{\mathbb{R}^k}[\phi_L(\sqrt{H_{x_1}+B}) - \phi_L(\sqrt{H_0+B})]$.
  2. Since $\widehat{\tilde{g}_\delta}$ is Schwartz, for every $m > k/2$ and every $N > k$, $|(1+u^2)^m \psi_L(u)| \le C_{m,N,\delta} L^{-N}$ and $|(1+u^2)^m \psi_L'(u)| \le C_{m,N,\delta} L^{-N}$ uniformly in $u$. On $\mathbb{T}_L^k$, min-max ($\lambda_j(H_{x_1}^{(L)}+B) \ge \frac{1}{2}\lambda_j(H_0^{(L)}+B)$) gives $\operatorname{Tr}_{\mathbb{T}_L^k}[|\psi_L(\sqrt{H_{x_1}^{(L)}+B})| + |\psi_L(\sqrt{H_0^{(L)}+B})|] \le C L^{k - N} \to 0$. On $\mathbb{R}^k$, for $V(x_1, \cdot) \in C_c^\infty(\mathbb{R}^k)$ the spectral shift function $\xi_{x_1}(\lambda)$ of $(H_{x_1}, H_0)$ satisfies $\int_{-B}^\infty |\xi_{x_1}(\lambda)|(1+\lambda+B)^{-m-1}\, d\lambda < \infty$ for $m > k/2$, so $\operatorname{Tr}_{\mathbb{R}^k}[\psi_L(\sqrt{H_{x_1}+B}) - \psi_L(\sqrt{H_0+B})] = \int_{-B}^\infty \frac{\psi_L'(\sqrt{\lambda+B})}{2\sqrt{\lambda+B}}\xi_{x_1}(\lambda)\, d\lambda \to 0$.
  3. The diagonal of $g_\delta'(H_0^{(L)})$ is a Riemann sum converging to $(2\pi)^{-k}\int_{\mathbb{R}^k} g_\delta'(|\xi|^2)\, d\xi$.

  Taking $L \to \infty$ (with dominated convergence on $x_1 \in [-R, R]$) and applying the $(d-1)$-dimensional induction hypothesis $L'_{2, d-1} \le L^{\mathrm{cl}}_{2, d-1}$ to each $t = \mu + \eta \in (\mu, \mu+\delta)$ gives
  $$R_{3/2}(\mu, V) \;\le\; L^{\mathrm{cl}}_{3/2, 1}\, L^{\mathrm{cl}}_{2, d-1} \int_0^\delta \rho_\delta(\eta)\left(\int_{\mathbb{R}^d} f_{3/2 + d/2}(\mu + \eta, V(x))\, dx\right) d\eta.$$
  Using the exact product identity $L^{\mathrm{cl}}_{3/2, 1}\cdot L^{\mathrm{cl}}_{2, d-1} = L^{\mathrm{cl}}_{3/2, d}$ (verified symbolically for $d = 2, \dots, 6$ in Suite 1) and letting $\delta \to 0^+$ yields
  $$R_{3/2}(\mu, V) \;\le\; L^{\mathrm{cl}}_{3/2, d} \int_{\mathbb{R}^d} f_{3/2 + d/2}(\mu, V(x))\, dx$$
  for all $V \in C_c^\infty(\mathbb{R}^d)$.

**Step C (Density extension to $L^2 \cap L^p$ and matching lower bound).**  
For any real $V \in L^2(\mathbb{R}^d) \cap L^p(\mathbb{R}^d)$ ($p = \gamma + d/2$), note $0 \le f_p(\mu, v) \le C(\mu, p)(v^2 + |v|^p)$. Pick $V_n \in C_c^\infty(\mathbb{R}^d)$ with $V_n \to V$ in both $L^2$ and $L^p$ (and pointwise a.e.); the RHS converges by dominated convergence, while $R_\gamma(\mu, V) \le \liminf_{n\to\infty} R_\gamma(\mu, V_n)$ by the variational characterization and lower semicontinuity (in particular for $d \ge 2$ and also $d = 1$ via the definition of $R_\gamma$ as the supremum over smooth finite-rank trial states). Applying Lemma 1 gives $L'_{\gamma, d} \le L^{\mathrm{cl}}_{\gamma, d}$ for all $\gamma \ge 3/2$ and all $d \ge 1$.

For the matching lower bound $L'_{\gamma, d} \ge L^{\mathrm{cl}}_{\gamma, d}$, take a weak slowly varying potential $V_\varepsilon(x) = \varepsilon \varphi(\delta x)$ with $\varphi \in C_c^\infty(\mathbb{R}^d) \setminus \{0\}$ and $\varepsilon \to 0^+$ followed by $\delta \to 0^+$: second-order perturbation theory gives
$$\lim_{\varepsilon \to 0^+} \frac{R_\gamma(\mu, V_\varepsilon)}{\varepsilon^2} = \int_{\mathbb{R}^d} \Phi_{\gamma,d}(|k|; \mu)\,|\widehat{\varphi_\delta}(k)|^2\,\frac{dk}{(2\pi)^d}, \qquad \lim_{\varepsilon\to 0^+} \frac{1}{\varepsilon^2}\int f_p(\mu, V_\varepsilon)\, dx = \frac{1}{2}p(p-1)\mu^{p-2}\|\varphi_\delta\|_{L^2}^2,$$
where $\Phi_{\gamma,d}(0; \mu) = \frac{1}{2}L^{\mathrm{cl}}_{\gamma,d} p(p-1)\mu^{p-2}$. Letting $\delta \to 0^+$ concentrates $|\widehat{\varphi_\delta}|^2$ at $k = 0$, proving $L'_{\gamma,d} \ge L^{\mathrm{cl}}_{\gamma,d}$. This completes the proof of Theorem 1. $\square$

---

## 2. Proof of Theorem 2

1. **Aizenman–Lieb monotonicity:** Directly from Lemma 1 (since $L_{\gamma_0, d} \le L'_{\gamma_0, d}$ by letting $\mu \to 0^+$ below).
2. **Zero-density lower bound $L'_{\gamma, d} \ge L_{\gamma, d}$:** Fix any nonzero $V \in C_c^\infty(\mathbb{R}^d)$. Taking $\mu \to 0^+$ (for $\gamma \ge 1$, $d \ge 1$) gives $\lim_{\mu \to 0^+} R_\gamma(\mu, V) = \operatorname{Tr}(-\Delta + V)_-^\gamma$ and $\lim_{\mu \to 0^+} \int f_p(\mu, V)\, dx = \int V_-^p\, dx$, hence $L_{\gamma,d} \le L'_{\gamma,d}$.
3. **Exact 1D Lindhard response at $k = 2\sqrt{\mu}$:** For $\mu = 1, d = 1$,
   $$\Phi_{1,1}(k; t) = \frac{1}{4\pi k}\log\left|\frac{k + 2\sqrt{t}}{k - 2\sqrt{t}}\right|.$$
   At $k = 2$, substituting $t = s^2$ ($dt = 2s\,ds$) and integrating by parts once (using $\frac{d}{ds}[-(1-s^2)^{\gamma-1}] = 2(\gamma-1)s(1-s^2)^{\gamma-2}$ and $\frac{d}{ds}\log\frac{1+s}{1-s} = \frac{2}{1-s^2}$) gives, for every $\gamma > 1$,
   $$\Phi_{\gamma,1}(2; 1) = \frac{\gamma}{4\pi}\int_0^1 (1 - s^2)^{\gamma-2}\, ds = \frac{\gamma}{8\pi}\, B\!\left(\frac{1}{2}, \gamma - 1\right) = \frac{\gamma}{8\sqrt{\pi}}\frac{\Gamma(\gamma - 1)}{\Gamma(\gamma - 1/2)}.$$
   Meanwhile,
   $$\Phi_{\gamma,1}(0; 1) = \frac{1}{2}\,L^{\mathrm{cl}}_{\gamma,1}\left(\gamma + \frac{1}{2}\right)\left(\gamma - \frac{1}{2}\right) = \frac{\gamma}{4\sqrt{\pi}}\frac{\Gamma(\gamma)}{\Gamma(\gamma - 1/2)}.$$
   Dividing yields the exact ratio
   $$\frac{\Phi_{\gamma,1}(2\sqrt{\mu}; \mu)}{\Phi_{\gamma,1}(0; \mu)} = \frac{1}{2(\gamma - 1)}.$$
   Testing $V_{\varepsilon,\delta}(x) = \varepsilon\cos(2\sqrt{\mu}\,x)\,\varphi(\delta x)$ with $\varepsilon \to 0^+$ then $\delta \to 0^+$ yields $L'_{\gamma,1} \ge \frac{1}{2(\gamma-1)}L^{\mathrm{cl}}_{\gamma,1} > L^{\mathrm{cl}}_{\gamma,1}$ for every $1 < \gamma < 3/2$. (Verified symbolically in Suite 1 and numerically to 10 digits in Suite 7.) $\square$

---

## 3. Independent Verification Summary

All numbers below are reproduced verbatim from [verification_output.txt](verification_output.txt), generated by running `python3 -W error -B verify_all.py` (all 7 parallel suites passing, **zero warnings**, exit code `0`, elapsed `53.87 s`).

### 3.1 Exact Identities & 1D Continuum Checks (Suites 1–2)
- **Suite 1 (SymPy):** Non-commuting $2 \times 2$ matrix truncation trace identity $= 0$ across all 9 sign sectors; Aizenman–Lieb Beta convolution lifting identity verified for all 3 terms; Laptev–Weidl factorization $L^{\mathrm{cl}}_{3/2,1}\cdot L^{\mathrm{cl}}_{2,d-1} = L^{\mathrm{cl}}_{3/2,d}$ verified for $d = 2, \dots, 6$; exact 1D Lindhard ratio $\Phi_{\gamma,1}(2)/\Phi_{\gamma,1}(0) = 1/(2(\gamma-1))$ verified symbolically at $\gamma = 11/10, 5/4, 4/3, 3/2, 2$.
- **Suite 2 (1D continuum, $\gamma = 3/2$):**
  - Reflectionless Pöschl–Teller $V = -2\operatorname{sech}^2(x)$ across $\mu \in \{0, 0.1, 0.5, 1, 2, 5, 10, 50\}$: $\max|R_{3/2} - 1| = 0.00\times 10^0$.
  - Positive Pöschl–Teller $V = V_0\operatorname{sech}^2(x)$ ($\mu = 1$): strictly below RHS for all $V_0 \in \{0.5, 1, 1.5, 2, 5, 20, 100\}$, ratio rising monotonically from $0.89888601$ ($V_0 = 1.5$) to $0.99842075$ ($V_0 = 100$).
  - Square barrier $V_0\mathbf{1}_{[-a,a]}$ ($\mu = 1$): ratio $= 0.77752533$ ($V_0=1.5, a=1$), $0.96508640$ ($V_0=2, a=5$), $0.98907160$ ($V_0=5, a=5$), $0.99200592$ ($V_0=10, a=2$).

### 3.2 Multi-Channel Jost–Pais, Flux Conservation, and Continuum BFZ Identity (Suites 3–4)
On the smooth compactly supported non-commuting complex Hermitian $2 \times 2$ potential $W(x)$ on $[-1.5, 1.5]$ with $\frac{3}{16}\int\operatorname{Tr}(W^2)\, dx = 1.742236731042$:

| Channels $e$ | Jost–Pais $O(h^6)$ rel. err | Max Wronskian err | $\min|\det A(\lambda)|$ | Cauchy loop err ($\Lambda_c=10, 60$) | $R_{3/2}$ | $I_{\mathrm{refl}}$ | BFZ abs. err |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `[0.0, 0.6]` | $6.21\times 10^{-9}$ | $2.22\times 10^{-14}$ | $1.0003066772$ | $4.10\times 10^{-12}$, $4.58\times 10^{-9}$ | $1.7115990601$ | $0.0306380081$ | $3.37\times 10^{-7}$ |
| `[0.0, 1.0]` | $6.40\times 10^{-9}$ | $2.09\times 10^{-14}$ | $1.0003010567$ | $1.74\times 10^{-12}$, $4.63\times 10^{-9}$ | $1.6890930361$ | $0.0531440329$ | $3.38\times 10^{-7}$ |

### 3.3 Non-Commuting $3 \times 3$ Mixed Open/Closed Truncation (Suite 5, $e = [0, 0.5, 1.4], \mu = 1$)

| Potential type | Trace id. err | Truncation gap | BFZ gap | Ratio $R_{3/2}/\mathrm{RHS}_{\mathrm{mat}}$ |
| :--- | :---: | :---: | :---: | :---: |
| `mixed sign + off-diag` | $8.9\times 10^{-16}$ | $+0.15220$ | $+0.08739$ | $0.95790331$ |
| `strong pos barrier + off-diag` | $8.9\times 10^{-16}$ | $+0.18073$ | $+0.08515$ | $0.95759517$ |
| `attractive well + off-diag` | $1.8\times 10^{-15}$ | $+0.05464$ | $+0.03906$ | $0.98558309$ |

### 3.4 Direct 2D Bloch-Averaged & 3D Radial Schrödinger Tests (Suite 6, $\mu = 1$)
- **2D ($4 \times 4$ shifted Monkhorst–Pack grid on $[-6, 6]^2$, $N = 24 \times 24$):** All 9 cases strictly satisfy $\mathrm{ratio} < 1$: well $-3e^{-0.5r^2}$ gives $0.958229$ ($\gamma=1.5$), $0.900486$ ($\gamma=2$), $0.769402$ ($\gamma=3$); barrier $+4e^{-0.5r^2}$ gives $0.903368, 0.904524, 0.902384$; anisotropic $3(x^2-y^2)e^{-0.5r^2}$ gives $0.759556, 0.637374, 0.418214$.
- **3D (radial partial waves $\ell = 0 \dots 10$, Dirichlet sine basis on $[0, 16]$, $N_r = 120$):** All 6 cases strictly satisfy $\mathrm{ratio} < 1$: well $-3e^{-0.4r^2}$ gives $0.865813$ ($\gamma=1.5$), $0.794150$ ($\gamma=2$); barrier $+5e^{-0.4r^2}$ gives $0.871226, 0.865937$; sign-changing $4(1-0.6r^2)e^{-0.4r^2}$ gives $0.750997, 0.673593$.

### 3.5 Generalized Lindhard Response Ratio (Suite 7, $\mu = 1$)
- $d = 1$ at $k = 2$: $\gamma = 1.10 \to 5.0000000000$, $\gamma = 1.25 \to 2.0000000000$, $\gamma = 1.40 \to 1.2500000000$, $\gamma = 1.50 \to 1.0000000000$ (with $\max = 1.00000002$ due to weak log singularity in 96-point Gauss–Legendre), $\gamma = 2.00 \to 0.5000000000$ ($\max = 0.99665998$), $\gamma = 3.00 \to 0.2500000000$ ($\max = 0.99002005$).
- $d = 2$ and $d = 3$ for $\gamma \in \{1.10, 1.25, 1.50, 2.00, 3.00\}$: every sampled $k$ satisfies $\Phi_{\gamma,d}(k;1)/\Phi_{\gamma,d}(0;1) \le 0.99665997 < 1$.

---

## 4. References

1. R. L. Frank, *The Lieb–Thirring inequalities: Recent results and open problems*, survey chapter (2020), [arXiv:2007.09326v1](https://arxiv.org/abs/2007.09326v1).
2. R. L. Frank, M. Lewin, E. H. Lieb, and R. Seiringer, *A positive density analogue of the Lieb–Thirring inequality*, Duke Math. J. **162**, no. 3 (2013) 435–495, [arXiv:1108.4246v2](https://arxiv.org/abs/1108.4246v2), [DOI:10.1215/00127094-2019477](https://doi.org/10.1215/00127094-2019477).
3. R. L. Frank, M. Lewin, E. H. Lieb, and R. Seiringer, *Energy cost to make a hole in the Fermi sea*, Phys. Rev. Lett. **106** (2011) 150402, [DOI:10.1103/physrevlett.106.150402](https://doi.org/10.1103/physrevlett.106.150402).
4. A. Laptev and T. Weidl, *Sharp Lieb–Thirring inequalities in high dimensions*, Acta Math. **184** (2000) 87–111, [arXiv:math-ph/9903007v2](https://arxiv.org/abs/math-ph/9903007v2), [DOI:10.1007/bf02392782](https://doi.org/10.1007/bf02392782).
5. M. Aizenman and E. H. Lieb, *On semi-classical bounds for eigenvalues of Schrödinger operators*, Phys. Lett. A **66** (1978) 427–429, [DOI:10.1016/0375-9601(78)90385-7](https://doi.org/10.1016/0375-9601(78)90385-7).
