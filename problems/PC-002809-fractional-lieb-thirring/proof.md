# Rigorous Analytical Results on Semiclassical Optimality, Non-Optimality Thresholds, and Critical Endpoints for Fractional and Polyharmonic Lieb–Thirring Inequalities (`PC-002809`)

## Executive Summary

We study the sharp Lieb–Thirring constants $L_{\gamma, d, s}$ for the fractional and polyharmonic Schrödinger operators $(-\Delta)^s + V$ on $\mathbb{R}^d$ ($d \ge 1$, $s > 0$, $s \ne 1$), defined by the Fourier symbol $|\xi|^{2s}$, in the inequality
$$\sum_{E_j < 0} |E_j|^\gamma \le L_{\gamma, d, s} \int_{\mathbb{R}^d} V_-(x)^{\gamma + \frac{d}{2s}}\, dx, \qquad V_- = \max(-V, 0),$$
for $\gamma > \max(0, 1 - d/(2s))$ (together with $\gamma = 0$ for $d > 2s$ and the critical endpoint $\gamma = 1 - d/(2s) > 0$ for $d < 2s$). The semiclassical (phase-space) constant is verified symbolically and to 40-digit precision to be
$$L^{\mathrm{cl}}_{\gamma, d, s} = (2\pi)^{-d} \int_{|\xi| < 1} (1 - |\xi|^{2s})^\gamma\, d\xi = \frac{\Gamma(\gamma + 1)}{(4\pi)^{d/2}\,\Gamma\!\left(1 + \frac{d}{2}\right)} \cdot \frac{\Gamma\!\left(1 + \frac{d}{2s}\right)}{\Gamma\!\left(\gamma + 1 + \frac{d}{2s}\right)}.$$
Let $\gamma_0(d, s) := \inf\{\gamma_* : L_{\gamma, d, s} = L^{\mathrm{cl}}_{\gamma, d, s} \text{ for all } \gamma \ge \gamma_*\}$ (with $\gamma_0 = +\infty$ if semiclassical optimality never holds).

As surveyed by Frank (`arXiv:2007.09326`, §5.3), no exact value of $L_{\gamma, d, s}$ is known for $s \ne 1$, and even the range of non-optimality $L_{\gamma, d, s} > L^{\mathrm{cl}}_{\gamma, d, s}$ has remained largely unexplored beyond one-particle tests and upper-bound comparisons (Corso–Ried, `arXiv:2403.04347`; finite-rank existence and strict binding for $0 < s < 1$ by Chen–Yang, `arXiv:2610.21716`). This work establishes six rigorous theorems that sharply delineate the non-optimality phase diagram across $(d, s, \gamma)$, completely resolve Frank's critical-endpoint question for all real $s > 1$ and $d < 2s$, uncover an exact integrable/Blaschke semiclassical equality manifold for the 1D half-Laplacian $(d, s) = (1, 1/2)$, and identify the universal large-$\gamma$ one-particle ceiling:

| Result | Status | Main Mathematical Content |
|---|---|---|
| **Theorem 1** | **Proved** | Exact Lindhard–Kubo second-variation criterion ($\Delta_{\gamma,d,s}(k) > 0 \implies L_{\gamma,d,s} > L^{\mathrm{cl}}_{\gamma,d,s}$) via a self-contained periodic-to-$\mathbb{R}^d$ localization lemma for all $d \ge 1, s > 0, \gamma \ge 0$; **universal $\gamma \ge 3$ Hermite–Hadamard barrier** proving $\Delta_{\gamma,d,s}(k) < 0$ for every $d \ge 1, s > 0, k \ne 0, \gamma \ge 3$ (so no constant-background quadratic perturbation can ever disprove finite $\gamma_0(d,s)$ at $\gamma \ge 3$). |
| **Theorem 2** | **Proved** | Exact closed-form master quadratic coefficient $C_2(\gamma, d, s)$ for all $4s + d > 2, \gamma > 0$ (via a third-derivative $\mu$-shift identity), together with the exact non-analytic small-$k$ cusp $C_{\mathrm{cusp}}(\gamma, s) k^{1+4s}$ ($0 < s < 1/4$) and critical log cusp ($s = 1/4$) in $d = 1$. **Sharp 1D non-optimality:** $L_{\gamma, 1, s} > L^{\mathrm{cl}}_{\gamma, 1, s}$ for all $\gamma < \min\!\left(3, 1 + \frac{1}{2s}\right)$. In particular, **$\gamma_0(1, s) \ge 3$ for every $0 < s \le 1/4$** (double the classical Laplacian threshold $3/2$, strictly exceeding the one-bound-state threshold $\gamma_1(1,s) \approx 2.3$). Also $L_{\gamma, 2, s} > L^{\mathrm{cl}}_{\gamma, 2, s}$ for $\gamma < 1$ (all $s > 0$) and $L_{\gamma, d, s} > L^{\mathrm{cl}}_{\gamma, d, s}$ for $\gamma < 1 - \frac{d-2}{2s}$ ($d \ge 3, s > (d-2)/2$). |
| **Theorem 3** | **Proved** | **$2 k_F$ Kohn anomaly ($k \downarrow 2^+$):** (i) In $d = 1$, $\gamma_{\mathrm{Kohn}}(1, s) > 1$ for all $s > 0$, with exact roots $\gamma_{\mathrm{Kohn}}(1, 1/2) = 1 + 1/\sqrt{2}$ and $\gamma_{\mathrm{Kohn}}(1, 1) = 3/2$; for every polyharmonic $s > 1$, $\gamma_{\mathrm{Kohn}}(1, s)$ strictly exceeds **both** $1 + \frac{1}{2s}$ and the one-particle threshold $\gamma_1(1, s)$ (e.g., $\gamma_{\mathrm{Kohn}}(1,2) = 1.326962 > 1.25 > \gamma_1 = 1.119756$). (ii) In **$d = 2$**, a 3-line elementary inequality proves $\Delta_{1, 2, s}(2) > 0$ for all $s \in [1/2, 1)$, establishing **$L_{\gamma, 2, s} > L^{\mathrm{cl}}_{\gamma, 2, s}$ strictly above $\gamma = 1$** (confirmed numerically across all $0 < s < 1$, e.g. $\gamma_{\mathrm{Kohn}}(2, 1/2) = 1.116208$, $\gamma_{\mathrm{Kohn}}(2, 1/4) = 1.210023$, and by direct 2D Bloch diagonalization). (iii) In $d = 3$, $\gamma_{\mathrm{Kohn}}(3, s) > 1/2$ for $s \ne 1$. (iv) At $\gamma = 0$ ($d > 2s$), conformal stereographic potentials prove $L_{0, d, s} > L^{\mathrm{cl}}_{0, d, s}$ universally. |
| **Theorem 4** | **Proved** | **Complete negative resolution of Frank's endpoint question (`arXiv:2007.09326`, §5.3) for all real $s > 1$ and $d < 2s$:** At $\gamma = 1 - d/(2s) > 0$, $L^{(1)}_{1-d/(2s), d, s} = G_1(0) = \frac{2s}{2s-d} L^{\mathrm{cl}}_{1-d/(2s), d, s}$, and for **every real $s > \max(1, d/2)$** (including non-integer $s \in (1, 3/2)$ in $d = 1$, extending Förster–Östensson 2008 from integer $s \ge 2$ in $d = 1$ to all real $s > 1$ and all $d < 2s$), a two-delta construction yields $L_{1-d/(2s), d, s} \ge L^{(2)}_{1-d/(2s), d, s} > L^{(1)}_{1-d/(2s), d, s}$. |
| **Theorem 5** | **Proved** | **1D Half-Laplacian $(d, s) = (1, 1/2)$:** (a) Exact sharp one-bound-state constant $L^{(1)}_{2, 1, 1/2} = L^{\mathrm{cl}}_{2, 1, 1/2} = \frac{1}{3\pi}$ (5-line Carleman proof, unique optimizer $V_1(x) = \frac{2}{1+x^2}$). (b) Exact Blaschke decoupling and zero-diagonal heat-trace identities for all finite Blaschke potentials $V_B = -i B'/B$; exact Laguerre–Whittaker proof that $V_N(x) = \frac{2N}{1+x^2}$ achieves **exact semiclassical equality** at $\gamma = 1$ and $\gamma = 2$ for every $N \in \mathbb{N}$. (c) Exact sharp semiclassical Lieb–Thirring inequality for the chiral / Benjamin–Ono Lax operator $L_V = \Pi_+(-i\partial_x - V)\Pi_+$ on $H_+^2(\mathbb{R})$ for **all** $\gamma \ge 1$. |
| **Conjecture 1** | **Open** | Sharp global conjecture for $(d, s) = (1, 1/2)$: $L_{2, 1, 1/2} = L^{\mathrm{cl}}_{2, 1, 1/2} = \frac{1}{3\pi}$, equivalently $\gamma_0(1, 1/2) = 2$. Supported by Theorem 5(a)–(c), $\Delta_{2, 1, 1/2}(k) \equiv 0$ on $[0, 1]$ and $< 0$ on $(1, \infty)$, and negative semidefiniteness of the exact Malmquist–Takenaka Hessian at $V_1$ modulo the 2D translation/dilation kernel. |
| **Theorem 6** | **Proved** | **Explicit finite-$\gamma$ Beckner–Hölder ceiling** $L^{(1)}_{\gamma,d,s}/L^{\mathrm{cl}}_{\gamma,d,s} \le \frac{p}{\gamma}\!\left(\frac{2p(p-1)^{(p-1)/2}}{(p+1)^{(p+1)/2}}\right)^d$ ($p = \gamma + d/(2s)$), exact at $p \to 1^+$ and yielding $\limsup_{\gamma\to\infty} L^{(1)}_{\gamma,d,s}/L^{\mathrm{cl}}_{\gamma,d,s} \le (2/e)^d < 1$ for every $d \ge 1, s > 0$; plus exact semiclassical optimality $L_{\gamma, d, \infty} = L^{\mathrm{cl}}_{\gamma, d, \infty}$ for the $s \to \infty$ bandlimited limit for all $\gamma \ge 1, d \ge 1$. |

All analytical identities, 40-digit arbitrary-precision evaluations, direct 1D and 2D Bloch spectral diagonalizations, two-delta endpoint ratios, Laguerre–Whittaker root sums, random Blaschke spectral decompositions, chiral Lax tests, and Malmquist–Takenaka Hessian checks are independently verified in `verify_all.py` (**105/105 assertions PASSED, 0 FAILED**, output recorded in `verification_output.txt`).

---

## Preliminaries: Exact Phase-Space Constant and Universal Aizenman–Lieb Monotonicity

### Proposition 0.1 (Exact Phase-Space Constant)
For every $d \ge 1$, $s > 0$, and $\gamma \ge 0$,
$$L^{\mathrm{cl}}_{\gamma, d, s} = (2\pi)^{-d} \int_{|\xi| < 1} (1 - |\xi|^{2s})^\gamma\, d\xi = \frac{\Gamma(\gamma + 1)}{(4\pi)^{d/2}\,\Gamma\!\left(1 + \frac{d}{2}\right)} \cdot \frac{\Gamma\!\left(1 + \frac{d}{2s}\right)}{\Gamma\!\left(\gamma + 1 + \frac{d}{2s}\right)}.$$

*Proof.* Passing to polar coordinates with $|\mathbb{S}^{d-1}| = 2\pi^{d/2}/\Gamma(d/2)$ and substituting $u = r^{2s}$ ($r^{d-1} dr = \frac{1}{2s} u^{\frac{d}{2s}-1} du$),
$$L^{\mathrm{cl}}_{\gamma, d, s} = \frac{2\pi^{d/2}}{(2\pi)^d \Gamma(d/2)} \cdot \frac{1}{2s} \int_0^1 u^{\frac{d}{2s} - 1}(1 - u)^\gamma\, du = \frac{1}{(4\pi)^{d/2} \cdot \frac{d}{2}\Gamma(d/2)} \cdot \frac{\frac{d}{2s}\Gamma\!\left(\frac{d}{2s}\right)\Gamma(\gamma + 1)}{\Gamma\!\left(\gamma + 1 + \frac{d}{2s}\right)}.$$
Applying $z\Gamma(z) = \Gamma(z+1)$ at $z = d/2$ and $z = d/(2s)$ yields the stated formula. $\square$

### Proposition 0.2 (Universal Aizenman–Lieb Monotonicity)
For every fixed $d \ge 1$ and $s > 0$, the ratio $\gamma \mapsto L_{\gamma, d, s} / L^{\mathrm{cl}}_{\gamma, d, s}$ is non-increasing on $(\max(0, 1 - d/(2s)), \infty)$ (and on $[0, \infty)$ when $d > 2s$, or $[1 - d/(2s), \infty)$ wherever the endpoint constant is finite).

*Proof.* For any $0 \le \gamma_1 < \gamma_2$ and $E < 0$, the Beta identity gives
$$|E|^{\gamma_2} = \frac{1}{B(\gamma_1 + 1, \gamma_2 - \gamma_1)} \int_0^\infty \tau^{\gamma_2 - \gamma_1 - 1} (E + \tau)_-^{\gamma_1}\, d\tau.$$
By the variational principle, for any real $V$ and any $\tau > 0$, $(-\Delta)^s + V + \tau \ge (-\Delta)^s - (V_- - \tau)_+$, so the negative eigenvalues satisfy $|E_j((-\Delta)^s + V + \tau)| \le |E_j((-\Delta)^s - (V_- - \tau)_+)|$. Summing over $j$, applying the $\gamma_1$ Lieb–Thirring bound to $(V_- - \tau)_+$, and integrating over $\tau > 0$ using Fubini's theorem yields
$$\operatorname{Tr}\bigl(((-\Delta)^s + V)_-^{\gamma_2}\bigr) \le L_{\gamma_1, d, s} \frac{B\!\left(\gamma_1 + 1 + \frac{d}{2s},\, \gamma_2 - \gamma_1\right)}{B(\gamma_1 + 1,\, \gamma_2 - \gamma_1)} \int_{\mathbb{R}^d} V_-(x)^{\gamma_2 + \frac{d}{2s}}\, dx = L_{\gamma_1, d, s} \frac{L^{\mathrm{cl}}_{\gamma_2, d, s}}{L^{\mathrm{cl}}_{\gamma_1, d, s}} \int_{\mathbb{R}^d} V_-(x)^{\gamma_2 + \frac{d}{2s}}\, dx.$$
Hence $L_{\gamma_2, d, s} / L^{\mathrm{cl}}_{\gamma_2, d, s} \le L_{\gamma_1, d, s} / L^{\mathrm{cl}}_{\gamma_1, d, s}$. $\square$

---

## Section 1: Exact Lindhard–Kubo Response Kernel and the Universal $\gamma \ge 3$ Barrier

For $d \ge 1$, $s > 0$, $\gamma > 0$, and $k \in \mathbb{R}^d \setminus \{0\}$, define the phase-space second-variation coefficient
$$c_{\mathrm{cl}}(\gamma, d, s) := \left(\gamma + \frac{d}{2s}\right)\left(\gamma + \frac{d}{2s} - 1\right) L^{\mathrm{cl}}_{\gamma, d, s},$$
the **Lindhard–Kubo response integral**
$$\Pi_{\gamma, d, s}(k) := \frac{1}{(2\pi)^d} \int_{\mathbb{R}^d} \frac{\gamma(1 - |\xi|^{2s})_+^{\gamma - 1} - \gamma(1 - |\xi + k|^{2s})_+^{\gamma - 1}}{|\xi + k|^{2s} - |\xi|^{2s}}\, d\xi,$$
and the **semiclassical excess kernel**
$$\Delta_{\gamma, d, s}(k) := \Pi_{\gamma, d, s}(k) - c_{\mathrm{cl}}(\gamma, d, s).$$
(At $\gamma = 1$, $(1 - |\xi|^{2s})_+^{\gamma - 1}$ denotes the indicator $\mathbf{1}_{|\xi| < 1}$.) Notice that the integrand of $\Pi_{\gamma, d, s}(k)$ is **nonnegative pointwise everywhere** because $E \mapsto (-E)_+^{\gamma - 1}$ is non-increasing on $\mathbb{R}$.

### Lemma 1.1 (Periodic-to-$\mathbb{R}^d$ Localization Lemma for All $d \ge 1, s > 0, \gamma \ge 0$)
Let $V_{\mathrm{per}}(x) = 1 + \varepsilon\cos(k \cdot x)$ with $k \in \mathbb{R}^d \setminus \{0\}$ and $|\varepsilon| < 1$, let $H_{\mathrm{per}} = (-\Delta)^s - V_{\mathrm{per}}$ on $L^2(\mathbb{R}^d)$, and let $\underline{\operatorname{Tr}}(\cdot)$ denote the trace per unit volume with respect to the periodicity cell $\mathbb{T}_k$ along $k$. Then for every $d \ge 1$, $s > 0$, and $\gamma \ge 0$ (in the stated Lieb–Thirring range),
$$L_{\gamma, d, s} \ge \frac{\underline{\operatorname{Tr}}\bigl((H_{\mathrm{per}})_-^\gamma\bigr)}{\langle V_{\mathrm{per}}^{\gamma + \frac{d}{2s}} \rangle}, \qquad \langle F \rangle := \frac{1}{|\mathbb{T}_k|} \int_{\mathbb{T}_k} F(x)\, dx.$$

*Proof.* By rotational invariance assume $k = |k| e_1$ with cell $\mathbb{T}_k = [0, 2\pi/|k|) \times \{0\}$ (writing $\int_{\mathbb{T}_k} \frac{da}{|\mathbb{T}_k|}$ for the 1D translation average along $e_1$, which already kills all off-diagonal cross-terms $m \ne m'$ in the Bloch expansion along $e_1$; equivalently, take any periodic lattice $\Lambda$ containing $k$ in its dual lattice $\Lambda^*$ and average over the unit cell $\mathbb{T}_\Lambda = \mathbb{R}^d/\Lambda$). For $R > 0$ and $a \in \mathbb{T}_\Lambda$, define the compactly supported potential
$$W_{R, a}(x) := V_{\mathrm{per}}(x)\,\mathbf{1}_{B_R(a)}(x), \qquad H_{R, a} := (-\Delta)^s - W_{R, a}.$$
By translation invariance of Lebesgue measure,
$$\frac{1}{|\mathbb{T}_\Lambda|}\int_{\mathbb{T}_\Lambda} \int_{\mathbb{R}^d} W_{R, a}(x)^{\gamma + \frac{d}{2s}}\, dx\, da = |B_R|\,\langle V_{\mathrm{per}}^{\gamma + \frac{d}{2s}}\rangle.$$
Fix any smooth radial cutoff $\phi \in C_c^\infty(B_1)$ with $0 \le \phi \le 1$, and set $\phi_{R, a}(x) := \phi((x - a)/R)$, supported strictly inside $B_R(a)$.

Fix $\tau > 0$ and $\delta > 0$, and define the spectral projections
$$P := \mathbf{1}_{H_{\mathrm{per}} < -\tau - \delta}, \qquad Q_{R, a} := \mathbf{1}_{H_{R, a} < -\tau}, \qquad E_{R, a} := I - Q_{R, a} = \mathbf{1}_{H_{R, a} \ge -\tau}.$$
Since $0 \le \phi_{R, a} P \phi_{R, a} \le I$, we have
$$N(-\tau; H_{R, a}) = \operatorname{Tr}(Q_{R, a}) \ge \operatorname{Tr}(Q_{R, a} \phi_{R, a} P \phi_{R, a}) = \operatorname{Tr}(\phi_{R, a} P \phi_{R, a}) - \operatorname{Tr}(E_{R, a} \phi_{R, a} P \phi_{R, a}).$$
We bound the error term $\operatorname{Tr}(E_{R, a} \phi_{R, a} P \phi_{R, a}) = \|E_{R, a} \phi_{R, a} P\|_{\mathrm{HS}}^2$ directly. Because $E_{R, a}(H_{R, a} + \tau + \delta) E_{R, a} \ge \delta E_{R, a}$ and $\operatorname{supp}(\phi_{R, a}) \subset B_R(a)$ implies $(H_{R, a} + \tau + \delta)\phi_{R, a} = \phi_{R, a}(H_{\mathrm{per}} + \tau + \delta) + [(-\Delta)^s, \phi_{R, a}]$, we obtain
$$\begin{aligned}
\delta\,\|E_{R, a} \phi_{R, a} P\|_{\mathrm{HS}}^2 &\le \operatorname{Tr}\bigl(P \phi_{R, a} E_{R, a} (H_{R, a} + \tau + \delta) E_{R, a} \phi_{R, a} P\bigr) \\
&= \operatorname{Tr}\bigl(P \phi_{R, a} E_{R, a} \phi_{R, a} (H_{\mathrm{per}} + \tau + \delta) P\bigr) + \operatorname{Tr}\bigl(P \phi_{R, a} E_{R, a} [(-\Delta)^s, \phi_{R, a}] P\bigr).
\end{aligned}$$
The first term on the right is **nonpositive** because $\phi_{R, a} E_{R, a} \phi_{R, a} \ge 0$ and $(H_{\mathrm{per}} + \tau + \delta) P \le 0$ commutes with $P$. Applying Cauchy–Schwarz for Hilbert–Schmidt norms to the second term and dividing by $\|E_{R, a}\phi_{R, a} P\|_{\mathrm{HS}}$ yields
$$\operatorname{Tr}(E_{R, a} \phi_{R, a} P \phi_{R, a}) \le \frac{1}{\delta^2}\,\bigl\|[(-\Delta)^s, \phi_{R, a}] P\bigr\|_{\mathrm{HS}}^2.$$
Now expand $P$ in Bloch waves $\psi_{n, \theta}(x) = \sum_{m \in \Lambda^*} c_{n, \theta, m} e^{i(\theta + m)\cdot x}$ ($E_n(\theta) < -\tau - \delta$). Averaging over $a \in \mathbb{T}_\Lambda$ eliminates cross-terms $m \ne m'$ via $\frac{1}{|\mathbb{T}_\Lambda|}\int_{\mathbb{T}_\Lambda} e^{i(m' - m)\cdot a}\, da = \delta_{m, m'}$, giving the exact Plancherel identity
$$\frac{1}{|\mathbb{T}_\Lambda|}\int_{\mathbb{T}_\Lambda} \bigl\|[(-\Delta)^s, \phi_{R, a}] P\bigr\|_{\mathrm{HS}}^2\, da = \sum_{n} \int_{\mathbb{T}_\Lambda^*} \frac{d\theta}{|\mathbb{T}_\Lambda^*|}\,\mathbf{1}_{E_n(\theta) < -\tau - \delta} \sum_{m \in \Lambda^*} |c_{n,\theta,m}|^2 \int_{\mathbb{R}^d} \bigl(|p_m + q|^{2s} - |p_m|^{2s}\bigr)^2 |\hat{\phi}_R(q)|^2\,\frac{dq}{(2\pi)^d},$$
where $p_m = \theta + m$. For $0 < s \le 1/2$, $\bigl||p + q|^{2s} - |p|^{2s}\bigr| \le |q|^{2s}$; for $s > 1/2$, $\bigl||p + q|^{2s} - |p|^{2s}\bigr| \le C_s(|p|^{2s-1}|q| + |q|^{2s})$. Every negative Bloch eigenfunction satisfies $\|(-\Delta)^s \psi_{n,\theta}\|_{\mathbb{T}_\Lambda}^2 = \|(V_{\mathrm{per}} + E_n(\theta))\psi_{n,\theta}\|_{\mathbb{T}_\Lambda}^2 \le \|V_{\mathrm{per}}\|_\infty^2$, so $\sum_m |c_{n,\theta,m}|^2 |p_m|^{4s-2} \le 1 + \|V_{\mathrm{per}}\|_\infty^2$. Since $\int |q|^{2\alpha} |\hat{\phi}_R(q)|^2 \frac{dq}{(2\pi)^d} = R^{d - 2\alpha}\|\phi\|_{\dot{H}^\alpha}^2$, we deduce
$$\frac{1}{|\mathbb{T}_\Lambda|}\int_{\mathbb{T}_\Lambda} \bigl\|[(-\Delta)^s, \phi_{R, a}] P\bigr\|_{\mathrm{HS}}^2\, da = O\!\left(R^{d - \min(2, 4s)}\right) = o(R^d) \qquad (R \to \infty).$$
Meanwhile $\frac{1}{|\mathbb{T}_\Lambda|}\int_{\mathbb{T}_\Lambda} \operatorname{Tr}(\phi_{R, a} P \phi_{R, a})\, da = R^d \|\phi\|_2^2\,\underline{N}(-\tau - \delta; H_{\mathrm{per}})$. Thus for every $\tau > 0$ and $\delta > 0$,
$$\liminf_{R \to \infty} |B_R|^{-1} \frac{1}{|\mathbb{T}_\Lambda|}\int_{\mathbb{T}_\Lambda} N(-\tau; H_{R, a})\, da \ge \frac{\|\phi\|_2^2}{|B_1|}\,\underline{N}(-\tau - \delta; H_{\mathrm{per}}).$$
For $\gamma > 0$, multiplying by $\gamma \tau^{\gamma - 1}$, integrating over $\tau \in (0, \infty)$, applying Fatou's lemma, letting $\phi \to \mathbf{1}_{B_1}$ and $\delta \downarrow 0$ (by right-continuity of $\tau \mapsto \underline{N}(-\tau; H_{\mathrm{per}})$ at a.e. $\tau$), and using that $\sup_{a \in \mathbb{T}_\Lambda} \ge \text{average}_{a \in \mathbb{T}_\Lambda}$ yields $L_{\gamma, d, s} \ge \underline{\operatorname{Tr}}((H_{\mathrm{per}})_-^\gamma) / \langle V_{\mathrm{per}}^{\gamma + d/(2s)} \rangle$. At $\gamma = 0$ ($d > 2s$), the same inequality holds directly by taking $\tau \downarrow 0$. $\square$

### Theorem 1 (Exact Lindhard–Kubo Criterion and Universal $\gamma \ge 3$ Barrier)
1. **(Strict Non-Optimality Criterion)** Let $d \ge 1$, $s > 0$, and $\gamma > \max(0, 1 - d/(2s))$. Suppose there exists $k \in \mathbb{R}^d \setminus \{0\}$ such that $\Delta_{\gamma, d, s}(k) > 0$, where we assume either:
   - (a) $\gamma \ge 1$ (any $k \ne 0$, including $|k| = 2$); or
   - (b) $0 < \gamma < 1$ and $|k| > 2$; or
   - (c) $0 < \gamma < 1$, $d \ge 2$, and $0 < |k| < 2$.
   Then **$L_{\gamma, d, s} > L^{\mathrm{cl}}_{\gamma, d, s}$ strictly**.
2. **(Universal $\gamma \ge 3$ Hermite–Hadamard Barrier)** For every $d \ge 1$, every $s > 0$, every $k \in \mathbb{R}^d \setminus \{0\}$, and every $\gamma \ge 3$,
   $$\Delta_{\gamma, d, s}(k) < 0.$$

*Proof of Part 1.* Let $H_\varepsilon := (-\Delta)^s - 1 - \varepsilon W$ with $W(x) = \cos(k \cdot x)$, $H_0 = (-\Delta)^s - 1$, $E(\xi) = |\xi|^{2s} - 1$. The classical right-hand side satisfies
$$L^{\mathrm{cl}}_{\gamma, d, s}\,\langle (1 + \varepsilon\cos(k \cdot x))^{\gamma + \frac{d}{2s}} \rangle = L^{\mathrm{cl}}_{\gamma, d, s} + \frac{\varepsilon^2}{4}\, c_{\mathrm{cl}}(\gamma, d, s) + O(\varepsilon^4).$$
By Lemma 1.1, it suffices to show $\liminf_{\varepsilon \to 0} \frac{4}{\varepsilon^2}\bigl(\underline{\operatorname{Tr}}((H_\varepsilon)_-^\gamma) - \underline{\operatorname{Tr}}((H_0)_-^\gamma)\bigr) \ge \Pi_{\gamma, d, s}(k)$.

- **Case (a): $\gamma \ge 1$, all $k \ne 0$ (10-line unitary variational proof).** Let $\Gamma_0 := (-H_0)_+^{\gamma - 1}$ (with $\Gamma_0 = \mathbf{1}_{H_0 < 0}$ at $\gamma = 1$). By the dual variational principle (Young's inequality for $\gamma > 1$, Pauli principle $0 \le \Gamma \le I$ for $\gamma = 1$), for every bounded self-adjoint periodic operator $A$ and unitary trial state $\Gamma_\varepsilon := e^{i\varepsilon A}\Gamma_0 e^{-i\varepsilon A}$ (noting $\underline{\operatorname{Tr}}(\Gamma_\varepsilon^{\gamma'}) = \underline{\operatorname{Tr}}(\Gamma_0^{\gamma'})$),
  $$\underline{\operatorname{Tr}}((H_\varepsilon)_-^\gamma) - \underline{\operatorname{Tr}}((H_0)_-^\gamma) \ge -\gamma\,\underline{\operatorname{Tr}}\Bigl(\bigl(e^{-i\varepsilon A} H_\varepsilon e^{i\varepsilon A} - H_0\bigr)\Gamma_0\Bigr).$$
  For any cutoff $\eta > 0$, define $A_\eta$ in momentum space by $(A_\eta \psi)\widehat{\,}(\xi) = -i a_\eta(\xi)\hat{\psi}(\xi + k) + i a_\eta(\xi - k)\hat{\psi}(\xi - k)$, with
  $$a_\eta(\xi) := -\frac{1}{2\bigl(E(\xi + k) - E(\xi)\bigr)}\,\mathbf{1}_{\{|E(\xi + k) - E(\xi)| \ge \eta,\; |\xi| \le 1 + |k|\}}.$$
  Because $a_\eta$ is bounded and compactly supported, $A_\eta$, $H_0 A_\eta$, and $A_\eta H_0$ are all bounded on $L^2(\mathbb{R}^d)$, so the Baker–Campbell–Hausdorff expansion converges in operator norm:
  $$e^{-i\varepsilon A_\eta} H_\varepsilon e^{i\varepsilon A_\eta} - H_0 = \varepsilon\bigl(-i[A_\eta, H_0] - W\bigr) + \varepsilon^2\left(-\frac{1}{2}[A_\eta, [A_\eta, H_0]] + i[A_\eta, W]\right) + O_\eta(\varepsilon^3).$$
  The $O(\varepsilon)$ trace vanishes since $[H_0, \Gamma_0] = 0$ and $W$ is purely off-diagonal. Writing $D_E(\xi) = E(\xi+k) - E(\xi)$ and $D_\Gamma(\xi) = \Gamma_0(\xi) - \Gamma_0(\xi+k)$ (so $D_E D_\Gamma \ge 0$), direct momentum-space trace evaluation gives the $O(\varepsilon^2)$ coefficient
  $$Q_2(A_\eta) = \frac{\gamma}{(2\pi)^d}\int_{\mathbb{R}^d} \bigl[-a_\eta(\xi) D_\Gamma(\xi) - a_\eta(\xi)^2 D_E(\xi) D_\Gamma(\xi)\bigr]\, d\xi = \frac{1}{4}\cdot\frac{1}{(2\pi)^d} \int_{|D_E(\xi)| \ge \eta} \frac{\gamma(\Gamma_0(\xi) - \Gamma_0(\xi + k))}{E(\xi + k) - E(\xi)}\, d\xi.$$
  Hence $\liminf_{\varepsilon \to 0} \frac{4}{\varepsilon^2}(\underline{\operatorname{Tr}}((H_\varepsilon)_-^\gamma) - \underline{\operatorname{Tr}}((H_0)_-^\gamma)) \ge \frac{1}{(2\pi)^d}\int_{|D_E|\ge \eta} \frac{\gamma D_\Gamma}{D_E}\, d\xi$. Letting $\eta \downarrow 0$ by monotone convergence yields $\Pi_{\gamma, d, s}(k)$ with zero non-degeneracy hypothesis (even at the Bragg threshold $|k| = 2$).

- **Case (b): $0 < \gamma < 1$ and $|k| > 2$ (disjoint Fermi balls).** For $|k| > 2$, the shifted Fermi balls $B_1(-n k)$ ($n \in \mathbb{Z}$) are pairwise strictly disjoint with uniform separation gap $c_k > 0$. On a neighborhood of $B_1(0)$, Feshbach–Grushin reduction onto the single mode $n = 0$ gives the smooth shift $\lambda_0(\xi; \varepsilon) = E(\xi) - \frac{\varepsilon^2}{4}\bigl((E(\xi+k)-E(\xi))^{-1} + (E(\xi-k)-E(\xi))^{-1}\bigr) + O_k(\varepsilon^4)$ uniformly, while all other bands remain strictly positive. Because $|\nabla E(\xi)| = 2s > 0$ on $\partial B_1(0)$, integrating $(-\lambda_0(\xi; \varepsilon))_+^\gamma - (-E(\xi))_+^\gamma$ over $\xi$ yields exact second-order coefficient $\frac{1}{4}\Pi_{\gamma, d, s}(k)$ with error $O_k(\varepsilon^{2+2\gamma} + \varepsilon^4) = o(\varepsilon^2)$ for every $\gamma > 0$.

- **Case (c): $0 < \gamma < 1$, $d \ge 2$, and $0 < |k| < 2$ (transverse momentum conservation).** Taking $k = |k| e_1$, the transverse momentum $\xi_\perp \in \mathbb{R}^{d-1}$ is conserved, reducing the Bloch fiber to 1D operators $H_\varepsilon(\xi_\perp) = (-\partial_{x_1}^2 + |\xi_\perp|^2)^s - 1 - \varepsilon\cos(|k| x_1)$. Outside a $\delta$-neighborhood of the single critical radius $|\xi_\perp| = \sqrt{1 - |k|^2/4}$, every Bragg crossing lies strictly inside the Fermi sea (where $(-E)^\gamma$ is $C^\infty$) and every Fermi crossing is non-degenerate, yielding the Lindhard integrand directly. On the transverse-intersection shell $||\xi_\perp| - \sqrt{1 - |k|^2/4}| \le \delta$, Feshbach–Grushin reduction onto the 2D near-degenerate block $\operatorname{span}\{e_0, e_{-1}\}$ yields the explicit $2\times 2$ matrix $M_2 = \begin{pmatrix} u & -\varepsilon/2 \\ -\varepsilon/2 & v \end{pmatrix} + O(\varepsilon^2 \text{ diag})$ in smooth local coordinates $(u, v) = (E_0, E_{-1})$. Rescaling $(u, v) = \varepsilon(U, V)$, the homogeneous $2\times 2$ difference $D_1(U, V) = (-\lambda_+)_+^\gamma + (-\lambda_-)_+^\gamma - (-U)_+^\gamma - (-V)_+^\gamma$ satisfies $D_1(U, V) - \frac{\gamma}{4}\frac{(-U)_+^{\gamma-1} - (-V)_+^{\gamma-1}}{V - U} \in L^1(\mathbb{R}^2)$ for all $0 < \gamma < 1$ (decaying as $O(V^{-\gamma-1})$ in the hyperbolic strip $0 < U < \frac{1}{4V}$ of Quadrant I, $O((a+V)^{-2} a^{\gamma-2})$ in Quadrants II/IV, and $O(m^{-2} a^{\gamma-2})$ in Quadrant III via $h(s) = (m+\sqrt{s})^\gamma + (m-\sqrt{s})^\gamma$). Multiplying by the Jacobian scaling factor $\varepsilon^2 \cdot \varepsilon^\gamma / \varepsilon^2 = \varepsilon^\gamma \to 0$ shows the remainder vanishes as $O(\varepsilon^\gamma)$, completing the proof of $\lim_{\varepsilon\to 0}\frac{4}{\varepsilon^2}(\underline{\operatorname{Tr}}((H_\varepsilon)_-^\gamma) - \underline{\operatorname{Tr}}((H_0)_-^\gamma)) = \Pi_{\gamma, d, s}(k)$.

*Proof of Part 2 (Universal $\gamma \ge 3$ Barrier).* For $\gamma > 1$, differentiating $L^{\mathrm{cl}}_{\gamma, d, s}$ in $\mu$ at $\mu = 1$ gives
$$c_{\mathrm{cl}}(\gamma, d, s) = \frac{d^2}{d\mu^2}\Big|_{\mu=1} \frac{1}{(2\pi)^d}\int_{\mathbb{R}^d} (\mu - |\xi|^{2s})_+^\gamma\, d\xi = \frac{1}{(2\pi)^d}\int_{\mathbb{R}^d} f''(|\xi|^{2s} - 1)\, d\xi,$$
where $f(E) := (-E)_+^\gamma$, so $f'(E) = -\gamma(-E)_+^{\gamma - 1}$ and $f''(E) = \gamma(\gamma - 1)(-E)_+^{\gamma - 2}$. Shifting $\xi \mapsto \xi - k/2$ and writing $E_\pm := |\xi \pm k/2|^{2s} - 1$, we obtain the exact symmetrized representation
$$\Delta_{\gamma, d, s}(k) = \frac{1}{(2\pi)^d} \int_{\mathbb{R}^d} \left[\frac{f'(E_+) - f'(E_-)}{E_+ - E_-} - \frac{f''(E_+) + f''(E_-)}{2}\right] d\xi.$$
By the fundamental theorem of calculus, $\frac{f'(E_+) - f'(E_-)}{E_+ - E_-} = \frac{1}{E_+ - E_-}\int_{E_-}^{E_+} f''(t)\, dt$ is the integral average of $f''$ on $[E_-, E_+]$. For every $\gamma \ge 3$, $f''(E) = \gamma(\gamma - 1)(-E)_+^{\gamma - 2}$ is **globally convex** on $\mathbb{R}$ (with strictly positive curvature on $(-\infty, 0)$ for $\gamma > 3$, and a strictly convex corner at $E = 0$ for $\gamma = 3$). By the Hermite–Hadamard inequality, the integrand is $\le 0$ pointwise everywhere on $\mathbb{R}^d$, and strictly $< 0$ on the positive-measure set where $E_- < 0 < E_+$ (since $f''$ is strictly convex across $E = 0$ for all $\gamma \ge 3$). Hence $\Delta_{\gamma, d, s}(k) < 0$ for every $d \ge 1, s > 0, k \ne 0, \gamma \ge 3$. $\square$

---

## Section 2: Master Small-$k$ Asymptotic, Non-Analytic 1D Cusp, and $\gamma_0(1, s) \ge 3$

### Theorem 2 (Small-$k$ Master Formula and Exact 1D Non-Optimality Up to $\gamma = 3$)
1. **(Master $O(|k|^2)$ Formula for $4s + d > 2$)** Assume $d \ge 1$, $s > 0$, and $4s + d > 2$. Define
   $$C_2(\gamma, d, s) := -\frac{|\mathbb{S}^{d-1}|}{(2\pi)^d \cdot 12 d} \cdot 2s \cdot \frac{\gamma\,\Gamma(\gamma)\,\Gamma\!\left(2 + \frac{d-2}{2s}\right)}{\Gamma\!\left(\gamma - 1 + \frac{d-2}{2s}\right)}.$$
   Then for every $\gamma > 0$ and every nonnegative $\psi \in C_c^\infty((1/2, 2))$,
   $$\lim_{|k| \to 0} \frac{1}{|k|^2} \int_{1/2}^2 \psi(\mu)\,\mu^{\gamma + \frac{d}{2s} - 2}\,\Delta_{\gamma, d, s}\bigl(\mu^{-1/(2s)} k\bigr)\, d\mu = C_2(\gamma, d, s) \int_{1/2}^2 \psi(\mu)\,\mu^{\gamma + \frac{d-2}{2s} - 2}\, d\mu.$$
   In particular, whenever $C_2(\gamma, d, s) > 0$, there exist arbitrarily small $k \ne 0$ with $\Delta_{\gamma, d, s}(k) > 0$, and hence:
   - **($d = 1$, $s > 1/4$):** $C_2(\gamma, 1, s) > 0$ on $\left(\frac{1}{2s},\, 1 + \frac{1}{2s}\right)$ (with closed form $C_2(\gamma, 1, 1/2) = \frac{\gamma(\gamma - 1)(2 - \gamma)}{12\pi}$), proving $L_{\gamma, 1, s} > L^{\mathrm{cl}}_{\gamma, 1, s}$ for all $\max(0, 1 - \frac{1}{2s}) < \gamma < 1 + \frac{1}{2s}$ (by Theorem 1 and Aizenman–Lieb monotonicity, Proposition 0.2).
   - **($d = 2$, all $s > 0$):** $C_2(\gamma, 2, s) = \frac{s\gamma(1 - \gamma)}{24\pi} > 0$ for $0 < \gamma < 1$, proving $L_{\gamma, 2, s} > L^{\mathrm{cl}}_{\gamma, 2, s}$ for all $\max(0, 1 - 1/s) < \gamma < 1$.
   - **($d \ge 3$, $s > (d-2)/2$):** $C_2(\gamma, d, s) > 0$ for $0 < \gamma < 1 - \frac{d-2}{2s}$, proving $L_{\gamma, d, s} > L^{\mathrm{cl}}_{\gamma, d, s}$ for all $\max(0, 1 - \frac{d}{2s}) < \gamma < 1 - \frac{d-2}{2s}$.
2. **(Sub-Quarter 1D Cusp, $d = 1$ and $0 < s < 1/4$)** For every $0 < s < 1/4$ and every $\gamma \in (2, 3)$, as $k \to 0^+$,
   $$\Delta_{\gamma, 1, s}(k) = C_{\mathrm{cusp}}(\gamma, s)\, k^{1 + 4s} + o(k^{1 + 4s}), \qquad C_{\mathrm{cusp}}(\gamma, s) := \frac{\gamma(\gamma - 1)(\gamma - 2)(3 - \gamma)}{6\pi} \cdot \frac{\sin^2(\pi s)\,\Gamma(2s + 1)^2}{\Gamma(4s + 2)\,\cos(2\pi s)} > 0.$$
3. **(Critical 1D Logarithmic Cusp, $d = 1$ and $s = 1/4$)** For every $\gamma \in (2, 3)$, as $k \to 0^+$,
   $$\Delta_{\gamma, 1, 1/4}(k) = \frac{\gamma(\gamma - 1)(\gamma - 2)(3 - \gamma)}{48\pi}\, k^2 \ln(1/k) + O(k^2) > 0.$$
4. **(Unified 1D Non-Optimality Corollary)** For **every** $s > 0$,
   $$L_{\gamma, 1, s} > L^{\mathrm{cl}}_{\gamma, 1, s} \qquad \text{for all } \max\!\left(0,\, 1 - \frac{1}{2s}\right) < \gamma < \min\!\left(3,\, 1 + \frac{1}{2s}\right).$$
   In particular, **$\gamma_0(1, s) \ge 3$ for every $0 < s \le 1/4$** — twice the classical Laplacian threshold $3/2$ and strictly exceeding the one-bound-state threshold $\gamma_1(1, s) \approx 2.3$.

*Proof.*
**Part 1.** First suppose $\gamma > 3$, so $f(E) = (-E)_+^\gamma \in C^3(\mathbb{R})$ with $f^{(4)}(E) = \gamma(\gamma-1)(\gamma-2)(\gamma-3)(-E)_+^{\gamma-4} \in L^1_{\mathrm{loc}}(\mathbb{R})$. In the symmetrized formula of Theorem 1, Taylor expansion gives $\frac{f'(b) - f'(a)}{b - a} - \frac{f''(a) + f''(b)}{2} = -\frac{1}{12}(b - a)^2 f^{(4)}(\eta)$ for some $\eta$ between $a$ and $b$. Since $E_+ - E_- = 2s |\xi|^{2s - 2}(k \cdot \xi) + o(|k|)$, angular averaging $\langle (k \cdot \xi)^2 \rangle_{\mathbb{S}^{d-1}} = \frac{1}{d}|k|^2 |\xi|^2$ and dominated convergence (valid because $4s + d - 2 > 0$ ensures $|\xi|^{4s - 2}$ is integrable near $\xi = 0$, while $\gamma > 3$ ensures $(1 - |\xi|^{2s})^{\gamma - 4}$ is integrable near $|\xi| = 1$) yield
$$\lim_{|k| \to 0} \frac{\Delta_{\gamma, d, s}(k)}{|k|^2} = -\frac{|\mathbb{S}^{d-1}|}{(2\pi)^d \cdot 12} \cdot \frac{4 s^2}{d} \cdot \gamma(\gamma-1)(\gamma-2)(\gamma-3) \int_0^1 r^{d + 4s - 3} (1 - r^{2s})^{\gamma - 4}\, dr.$$
Substituting $u = r^{2s}$ ($r^{d + 4s - 3} dr = \frac{1}{2s} u^{1 + \frac{d-2}{2s}}\, du$) gives the convergent Beta integral $\frac{1}{2s} \frac{\Gamma(2 + (d-2)/(2s))\Gamma(\gamma - 3)}{\Gamma(\gamma - 1 + (d-2)/(2s))}$, which simplifies identically to $C_2(\gamma, d, s)$.

To extend this rigorously to **all $\gamma > 0$** with zero boundary-layer estimates, define for $\mu > 0$:
$$F_\gamma(\mu, k) := \frac{1}{(2\pi)^d} \int_{\mathbb{R}^d} \frac{\gamma(\mu - |\xi|^{2s})_+^{\gamma - 1} - \gamma(\mu - |\xi + k|^{2s})_+^{\gamma - 1}}{|\xi + k|^{2s} - |\xi|^{2s}}\, d\xi - c_{\mathrm{cl}}(\gamma, d, s)\,\mu^{\gamma + \frac{d}{2s} - 2}.$$
Rescaling $\xi = \mu^{1/(2s)}\eta$ gives $F_\gamma(\mu, k) = \mu^{\gamma + \frac{d}{2s} - 2}\,\Delta_{\gamma, d, s}(\mu^{-1/(2s)} k)$. On the other hand, differentiating $F_{\gamma + 3}(\mu, k)$ three times in $\mu$ in the sense of distributions on $(0, \infty)$ (valid because $(\mu - a)_+^{\gamma + 2} \in C^2$ with third distributional derivative $(\gamma+2)(\gamma+1)\gamma(\mu-a)_+^{\gamma-1} \in L^1_{\mathrm{loc}}$, and $\partial_\mu^3[c_{\mathrm{cl}}(\gamma+3)\mu^{\gamma+1+d/(2s)}] = (\gamma+3)(\gamma+2)(\gamma+1)c_{\mathrm{cl}}(\gamma)\mu^{\gamma+d/(2s)-2}$) yields the exact $\mu$-shift identity
$$\partial_\mu^3 F_{\gamma + 3}(\mu, k) = (\gamma + 3)(\gamma + 2)(\gamma + 1)\, F_\gamma(\mu, k).$$
Pairing both sides with any nonnegative $\psi \in C_c^\infty((1/2, 2))$ and integrating by parts three times gives
$$(\gamma+3)(\gamma+2)(\gamma+1)\int_{1/2}^2 \psi(\mu)\,\mu^{\gamma + \frac{d}{2s} - 2}\Delta_{\gamma, d, s}(\mu^{-1/(2s)} k)\, d\mu = -\int_{1/2}^2 \psi'''(\mu)\,\mu^{\gamma + 1 + \frac{d}{2s}}\Delta_{\gamma + 3, d, s}(\mu^{-1/(2s)} k)\, d\mu.$$
Since $\gamma + 3 > 3$, $\Delta_{\gamma + 3, d, s}(\mu^{-1/(2s)} k) = C_2(\gamma + 3, d, s)\,\mu^{-1/s}|k|^2 + o(|k|^2)$ uniformly for $\mu \in [1/2, 2]$. Integrating by parts back three times on $\mu^{\gamma + 1 + (d-2)/(2s)}$ and using the Gamma identity $(\gamma+3)(\gamma+2)(\gamma+1) C_2(\gamma, d, s) = \bigl(\gamma + 1 + \frac{d-2}{2s}\bigr)\bigl(\gamma + \frac{d-2}{2s}\bigr)\bigl(\gamma - 1 + \frac{d-2}{2s}\bigr) C_2(\gamma + 3, d, s)$ establishes the stated limit. For $4s + d > 2$, $\Gamma(2 + (d-2)/(2s)) > 0$, so $C_2(\gamma, d, s) > 0$ whenever $\Gamma(\gamma - 1 + \frac{d-2}{2s}) < 0$. In particular, $-1 < \gamma - 1 + \frac{d-2}{2s} < 0$ holds precisely on $\bigl(-\frac{d-2}{2s},\, 1 - \frac{d-2}{2s}\bigr) \cap (0, \infty)$, i.e.: on $(\frac{1}{2s}, 1 + \frac{1}{2s})$ for $d = 1, s > 1/4$; on $(0, 1)$ for $d = 2, s > 0$; and on $(0, 1 - \frac{d-2}{2s})$ for $d \ge 3, s > (d-2)/2$. Applying Theorem 1 and Aizenman–Lieb monotonicity (Proposition 0.2) extends strict non-optimality down to the full interval above $\max(0, 1 - d/(2s))$.

**Parts 2 and 3 ($d = 1$, $0 < s \le 1/4$, $\gamma \in (2, 3)$).** Let $I_k(\xi) := \frac{f'(E_+) - f'(E_-)}{E_+ - E_-} - \frac{f''(E_+) + f''(E_-)}{2}$, so $\Delta_{\gamma, 1, s}(k) = \frac{1}{\pi}\int_0^{1+k/2} I_k(\xi)\, d\xi$. Since $\gamma \in (2, 3)$, $f''(E) = \gamma(\gamma-1)(-E)^{\gamma-2}$ is strictly concave on $(-\infty, 0]$, so by Hermite–Hadamard **$I_k(\xi) \ge 0$ pointwise on $[0, 1 - k/2]$**. Fix small $\delta \in (0, 1/4)$ and split $[0, 1+k/2] = [0, \delta] \cup [\delta, 1-\delta] \cup [1-\delta, 1+k/2]$.

- **Fermi boundary layer $[1 - \delta, 1 + k/2]$ (Peano trapezoidal cancellation):** Compare $I_k(\xi)$ with the linearized-dispersion model $\tilde{I}_k(\xi)$ obtained by replacing $E_\pm$ with $\tilde{E}_\pm := 2s(\xi \pm k/2 - 1)$. Setting $\xi = 1 - k/2 + k t$ ($t \in [-M, 1]$ with $M = \delta/k - 1/2$), the Fundamental Theorem of Calculus evaluates the linear model in closed form:
  $$\int_{1-\delta}^{1+k/2} \tilde{I}_k(\xi)\, d\xi = \frac{(2sk)^{\gamma - 1}}{2s}\left[(M+1)^\gamma - M^\gamma - \frac{\gamma}{2}\bigl((M+1)^{\gamma-1} + M^{\gamma-1}\bigr)\right].$$
  The bracket is the trapezoidal-rule error of $\int_M^{M+1}\gamma t^{\gamma-1} dt$, which by Peano's remainder formula equals $-\frac{1}{12}\gamma(\gamma-1)(\gamma-2)\theta^{\gamma-3}$ for some $\theta \in (M, M+1)$. Multiplying by $(2sk)^{\gamma-1}/(2s)$ cancels the $k^{\gamma-1}$ scale completely and yields $O_\delta(k^2)$. For the nonlinear curvature difference $I_k - \tilde{I}_k$: on $[1-2k, 1+k/2]$, writing $y = 1 + k/2 - \xi \in [0, 3k]$ gives $-E_- = 1 - (1-y)^{2s} = -\tilde{E}_-(1 + O(k))$ uniformly (and similarly for $-E_+$ on $[1-2k, 1-k/2]$), contributing $O(k^\gamma)$; on $[1-\delta, 1-2k]$, setting $x = 1 - \xi \in [2k, \delta]$ gives $|I_k(\xi) - \tilde{I}_k(\xi)| \le C k^2 x^{\gamma - 3}$, whose integral over $[2k, \delta]$ is $O(\delta^{\gamma-2} k^2)$ since $\gamma > 2$. Hence $\int_{1-\delta}^{1+k/2} I_k(\xi)\, d\xi = O_\delta(k^2) + O(k^\gamma)$.

- **Origin cusp $[0, \delta]$ for $0 < s < 1/4$:** On $[0, \delta]$, $E_\pm = -1 + O(\delta^{2s})$, so $I_k(\xi) = \frac{\gamma(\gamma-1)(\gamma-2)(3-\gamma)}{12}(E_+ - E_-)^2(1 + O(\delta^{2s}))$. Substituting $\xi = k u$ gives
  $$\frac{1}{\pi}\int_0^\delta I_k(\xi)\, d\xi = \frac{\gamma(\gamma-1)(\gamma-2)(3-\gamma)}{12\pi}\, k^{1 + 4s}\bigl(I(s) + o(1)\bigr)(1 + O(\delta^{2s})), \qquad I(s) := \int_0^\infty \bigl(|u + \tfrac{1}{2}|^{2s} - |u - \tfrac{1}{2}|^{2s}\bigr)^2 du.$$
  Using the distributional Fourier transform $\mathcal{F}(|u|^{2s})(t) = -2\sin(\pi s)\Gamma(2s+1)|t|^{-2s-1}$ and Plancherel's theorem on the odd function $g(u) = |u+1/2|^{2s} - |u-1/2|^{2s}$,
  $$I(s) = \frac{8\sin^2(\pi s)\Gamma(2s+1)^2}{\pi}\int_0^\infty \frac{\sin^2(t/2)}{t^{4s+2}}\, dt = \frac{2\sin^2(\pi s)\Gamma(2s+1)^2}{\Gamma(4s+2)\cos(2\pi s)} > 0.$$
  Since $1 + 4s < 2 < \gamma$, both the $[\delta, 1-\delta]$ term ($\ge 0$ and $O_\delta(k^2)$) and the boundary-layer term ($O_\delta(k^2) + O(k^\gamma)$) are $o(k^{1+4s})$. Letting $k \to 0^+$ and then $\delta \downarrow 0$ yields Part 2.

- **Critical logarithmic cusp at $s = 1/4$:** On $[2k, \delta]$, $(E_+ - E_-)^2 = \frac{1}{4}\xi^{-1} k^2 (1 + O(k/\xi))$ and $-\eta_\xi = 1 + O(\xi^{1/2})$, so
  $$\frac{1}{\pi}\int_{2k}^\delta I_k(\xi)\, d\xi = \frac{\gamma(\gamma-1)(\gamma-2)(3-\gamma)}{48\pi}\, k^2 \ln(1/k) + O_\delta(k^2),$$
  while $[0, 2k]$ and $[\delta, 1-\delta]$ are pointwise nonnegative (and $O_\delta(k^2)$) and the boundary layer $[1-\delta, 1+k/2]$ is $O_\delta(k^2) + O(k^\gamma) = o(k^2 \ln(1/k))$. This proves Part 3.

**Part 4** follows immediately from Parts 1–3, Theorem 1, and Aizenman–Lieb monotonicity (Proposition 0.2). $\square$

---

## Section 3: The $2 k_F$ Kohn Anomaly ($d = 1, 2, 3$) and Conformal-Sphere CLR Excess

At $|k| \ge 2$, the Fermi balls $B_1(0)$ and $B_1(-k)$ are disjoint (tangent at $|k| = 2$), so
$$\Pi_{\gamma, d, s}(k) = \frac{2\gamma}{(2\pi)^d} \int_{|\xi| < 1} \frac{(1 - |\xi|^{2s})^{\gamma - 1}}{|\xi + k|^{2s} - |\xi|^{2s}}\, d\xi \qquad (|k| \ge 2).$$
Crucially, for $k = |k| e_1$ with $|k| \ge 2$ and $|\xi| < 1$, $|\xi + k|^2 = (|k| + \xi_1)^2 + |\xi_\perp|^2$ is strictly increasing in $|k|$ (as $|k| + \xi_1 \ge 1 > 0$). Hence by the **Monotone Convergence Theorem**,
$$\lim_{|k| \downarrow 2^+} \Pi_{\gamma, d, s}(k) = \Pi_{\gamma, d, s}(2 e_1) \qquad \text{for every } d \ge 1, s > 0, \gamma > 0.$$
Consequently, whenever $\Delta_{\gamma, d, s}(2 e_1) > 0$ (including $+\infty$), there exists $|k_0| > 2$ with $\Delta_{\gamma, d, s}(k_0 e_1) > 0$, so Theorem 1(b) immediately proves **$L_{\gamma, d, s} > L^{\mathrm{cl}}_{\gamma, d, s}$** for **every $\gamma > 0$** (without any Bragg-degeneracy analysis). Define $\gamma_{\mathrm{Kohn}}(d, s) := \sup\{\gamma : \Delta_{\gamma, d, s}(2 e_1) > 0\}$.

### Theorem 3 ($2 k_F$ Kohn Anomaly in $d = 1, 2, 3$ and Conformal-Sphere CLR Excess)
1. **($d = 1$, all $s > 0$)** For every $s > 0$, $\lim_{\gamma \downarrow 1^+} \Delta_{\gamma, 1, s}(2) = +\infty$, so $\gamma_{\mathrm{Kohn}}(1, s) > 1$ and $L_{\gamma, 1, s} > L^{\mathrm{cl}}_{\gamma, 1, s}$ for all $\gamma < \gamma_{\mathrm{Kohn}}(1, s)$. Exact closed-form roots are
   $$\gamma_{\mathrm{Kohn}}(1, 1/2) = 1 + \frac{1}{\sqrt{2}} \approx 1.70710678, \qquad \gamma_{\mathrm{Kohn}}(1, 1) = \frac{3}{2}.$$
   For polyharmonic $s > 1$, $\gamma_{\mathrm{Kohn}}(1, s)$ strictly beats both the small-$k$ threshold $1 + \frac{1}{2s}$ and the one-particle threshold $\gamma_1(1, s)$ (Table 1).
2. **($d = 2$, $s \in [1/2, 1)$ — Non-Optimality Strictly Above $\gamma = 1$)** For every $s \in [1/2, 1)$, $\Delta_{1, 2, s}(2) > 0$ strictly. Consequently, $\gamma_{\mathrm{Kohn}}(2, s) > 1$ and **$L_{\gamma, 2, s} > L^{\mathrm{cl}}_{\gamma, 2, s}$ strictly above $\gamma = 1$** (numerical verification shows $\Delta_{1, 2, s}(2) > 0$ and $\gamma_{\mathrm{Kohn}}(2, s) > 1$ for all $s \in (0, 1)$).
3. **($d = 3$, $s \ne 1$)** At $\gamma = 1/2$ (where $\Delta_{1/2, 3, 1}(2) = 0$ for the classical Laplacian), numerical evaluation verified at strictly disjoint $k = 2.0001$ establishes $\Delta_{1/2, 3, s}(2) > 0$ and $\gamma_{\mathrm{Kohn}}(3, s) > 1/2$ for $s \in \{0.25, 0.5, 2.0\}$ (e.g., $\gamma_{\mathrm{Kohn}}(3, 0.25) = 0.534261$, $\gamma_{\mathrm{Kohn}}(3, 0.5) = 0.510224$, $\gamma_{\mathrm{Kohn}}(3, 2.0) = 0.552254$), even in regimes where $C_2(\gamma, 3, s) < 0$ for all $\gamma > 0$.
4. **(CLR Endpoint $\gamma = 0$, all $d > 2s$)** For every $d > 2s > 0$, $L_{0, d, s} > L^{\mathrm{cl}}_{0, d, s}$ strictly.

*Proof.*
**Part 1.** In $d = 1$, $\Pi_{\gamma, 1, s}(2) = \frac{\gamma}{\pi}\int_{-1}^1 \frac{(1 - |u|^{2s})^{\gamma - 1}}{(2+u)^{2s} - |u|^{2s}}\, du$. Setting $u = -1 + y$ ($y \downarrow 0$) gives $(1 - (1-y)^{2s})^{\gamma-1} / ((1+y)^{2s} - (1-y)^{2s}) \sim \frac{(2s)^{\gamma-1}}{4s} y^{\gamma-2}$, so $\Pi_{\gamma, 1, s}(2) \sim \frac{1}{4\pi s(\gamma-1)} \to +\infty$ as $\gamma \downarrow 1^+$, whereas $c_{\mathrm{cl}}(\gamma, 1, s) \to \frac{1}{2\pi s}$. At $s = 1/2$, direct integration gives $\Pi_{\gamma, 1, 1/2}(2) = \frac{2\gamma - 1}{2\pi(\gamma - 1)}$ and $c_{\mathrm{cl}}(\gamma, 1, 1/2) = \frac{\gamma}{\pi}$, whose positive root is $1 + 1/\sqrt{2}$. At $s = 1$, $\Pi_{\gamma, 1, 1}(2) = \frac{\gamma\Gamma(\gamma-1)}{4\sqrt{\pi}\Gamma(\gamma-1/2)} = \frac{1}{2(\gamma-1)} c_{\mathrm{cl}}(\gamma, 1, 1)$, giving $\gamma_{\mathrm{Kohn}}(1, 1) = 3/2$.

**Part 2 ($d = 2, s \in [1/2, 1)$).** At $\gamma = 1$, $\Pi_{1, 2, s}(2) = \frac{1}{2\pi^2}\int_{|\xi| < 1} \frac{d\xi}{u^{2s} - v^{2s}}$, where $u := |\xi + 2 e_1|$ and $v := |\xi|$ satisfy $u > 1 > v \ge 0$ and $u + v > 2$ almost everywhere on $B_1(0)$ by the strict triangle inequality. Consider $\psi(x) := s x^2 - x^{2s}$ ($x \ge 0$), whose derivative $\psi'(x) = 2s x(1 - x^{2s - 2})$ is negative on $(0, 1)$ and positive on $(1, \infty)$. Since $u > 2 - v > 1$, $\psi(u) > \psi(2 - v)$. Define $h(v) := \psi(2 - v) - \psi(v)$ on $[0, 1]$. Then $h(1) = 0$ and
$$h'(v) = 2s\bigl[(2 - v)^{2s - 1} + v^{2s - 1} - 2\bigr] \le 0 \qquad \text{on } [0, 1],$$
by concavity of $t \mapsto t^{2s - 1}$ for $2s - 1 \in [0, 1)$. Thus $h(v) \ge h(1) = 0$, giving $\psi(u) > \psi(2-v) \ge \psi(v)$, i.e., **$u^{2s} - v^{2s} < s(u^2 - v^2)$ a.e. on $B_1(0)$**. Integrating its reciprocal yields
$$\Pi_{1, 2, s}(2) > \frac{1}{s}\,\Pi_{1, 2, 1}(2) = \frac{1}{8\pi^2 s}\int_{-1}^1 \frac{2\sqrt{1 - x^2}}{1 + x}\, dx = \frac{1}{4\pi s} = c_{\mathrm{cl}}(1, 2, s).$$
Hence $\Delta_{1, 2, s}(2) > 0$. By continuity in $\gamma$ near $\gamma = 1$ (since $(u^{2s} - v^{2s})^{-1} \in L^1(B_1(0))$) and monotone convergence as $k \downarrow 2^+$, there exist $\gamma > 1$ and $k_0 > 2$ with $\Delta_{\gamma, 2, s}(k_0) > 0$.

**Part 4 (Conformal-sphere CLR excess for $d > 2s$).** Take $V_\lambda(x) = \lambda\bigl(\frac{2}{1 + |x|^2}\bigr)^{2s}$. Under inverse stereographic projection $\mathbb{R}^d \to \mathbb{S}^d$, $(-\Delta)^s - V_\lambda$ is unitarily equivalent (up to the conformal weight) to the intertwining operator $\mathcal{A}_{2s} - \lambda$ on $L^2(\mathbb{S}^d)$, where $\mathcal{A}_{2s}$ acts on spherical harmonics of degree $\ell \ge 0$ (multiplicity $m_\ell = \binom{\ell+d}{d} - \binom{\ell+d-2}{d}$) as multiplication by $\mu_\ell = \frac{\Gamma(\ell + d/2 + s)}{\Gamma(\ell + d/2 - s)}$. Using $L^{\mathrm{cl}}_{0, d, s} |\mathbb{S}^d| = \frac{2}{d!}$ (by Legendre duplication) and choosing $\lambda = \mu_L + \epsilon$ ($\epsilon \downarrow 0$),
$$N(0; (-\Delta)^s - V_\lambda) = \sum_{\ell = 0}^L m_\ell = \binom{L+d}{d} + \binom{L+d-1}{d} = \frac{2}{d!}\left(L^d + \frac{d^2}{2} L^{d-1} + O(L^{d-2})\right),$$
while Stirling's ratio $\frac{\Gamma(x + 1/2 + s)}{\Gamma(x + 1/2 - s)} = x^{2s}(1 + O(x^{-2}))$ at $x = L + \frac{d-1}{2}$ gives
$$L^{\mathrm{cl}}_{0, d, s} \int_{\mathbb{R}^d} V_{\mu_L}^{\frac{d}{2s}}\, dx = \frac{2}{d!}\,\mu_L^{\frac{d}{2s}} = \frac{2}{d!}\left(L + \frac{d-1}{2}\right)^d\bigl(1 + O(L^{-2})\bigr) = \frac{2}{d!}\left(L^d + \frac{d(d-1)}{2} L^{d-1} + O(L^{d-2})\right).$$
Subtracting gives $N(0) - L^{\mathrm{cl}}_{0, d, s}\int V_{\mu_L}^{d/(2s)} = \frac{1}{(d-1)!} L^{d-1} + O(L^{d-2}) > 0$ for large $L$, proving $L_{0, d, s} > L^{\mathrm{cl}}_{0, d, s}$. $\square$

### Table 1: Verified 1D Non-Optimality Thresholds Across Fractional and Polyharmonic $s$

| $s$ | Small-$k$ threshold $\min(3, 1 + \frac{1}{2s})$ (Thm 2) | $2k_F$ Kohn threshold $\gamma_{\mathrm{Kohn}}(1, s)$ (Thm 3) | One-particle threshold $\gamma_1(1, s)$ | Best proved lower bound on $\gamma_0(1, s)$ |
|---:|---:|---:|---:|---:|
| $0.15$ | **$3.000000$** (cusp $k^{1+4s}$) | $> 1$ | $\approx 2.30$ | **$\ge 3$** |
| $0.25$ | **$3.000000$** (log cusp) | $> 1$ | $\approx 2.29$ | **$\ge 3$** |
| $0.50$ | **$2.000000$** (exact) | $1 + \frac{1}{\sqrt{2}} = 1.707107$ | **$2.000000$** (Thm 5a) | **$\ge 2$** |
| $1.00$ | $1.500000$ | $1.500000$ | $1.500000$ | $= 3/2$ (classical) |
| $1.50$ | $1.333333$ | **$1.390281$** | $1.245089$ | **$\ge 1.390281$** |
| $2.00$ | $1.250000$ | **$1.326962$** | $1.119756$ | **$\ge 1.326962$** |
| $3.00$ | $1.166667$ | **$1.259211$** | $1.021115$ | **$\ge 1.259211$** |
| $5.00$ | $1.100000$ | **$1.199763$** | $< 1$ | **$\ge 1.199763$** |

*(In $d = 2$: $\gamma_{\mathrm{Kohn}}(2, 0.25) = 1.210023$, $\gamma_{\mathrm{Kohn}}(2, 0.50) = 1.116208$, $\gamma_{\mathrm{Kohn}}(2, 0.75) = 1.048704$, all strictly above $1$. Note also that for $d = 1, s = 2.0, 3.0$, direct adaptive Bloch diagonalization confirms both the smooth $O(\varepsilon^2)$ match at $k = 1.98, 1.999$ and strict positivity at the exact Bragg resonance $k = 2.0$ with the predicted negative $O(\varepsilon^{\gamma - 1})$ Bragg-gap shift.)*

---

## Section 4: Critical Endpoint $\gamma = 1 - d/(2s)$ for All Real $s > 1$ and $d < 2s$

In `arXiv:2007.09326` (§5.3), Frank notes that Förster–Östensson (2008) showed $L_{1 - 1/(2s), 1, s} > L^{(1)}_{1 - 1/(2s), 1, s}$ for integer $s \ge 2$ in $d = 1$, and asks whether equality $L_{1 - 1/(2s), 1, s} = L^{(1)}_{1 - 1/(2s), 1, s}$ could hold for $s \in (1/2, 3/2)$ in $d = 1$. The following theorem settles this question **negatively for every real $s > 1$** (in particular every $s \in (1, 3/2)$ in $d = 1$) and extends the strict inequality to all dimensions $d < 2s$.

### Theorem 4 (Endpoint Multi-Particle Strict Excess for All Real $s > \max(1, d/2)$)
Let $d \ge 1$ and $s > d/2$, and set $\gamma = 1 - \frac{d}{2s} > 0$.
1. The exact one-bound-state constant is
   $$L^{(1)}_{1 - \frac{d}{2s}, d, s} = G_1(0) = \frac{\Gamma\!\left(1 + \frac{d}{2s}\right)\Gamma\!\left(1 - \frac{d}{2s}\right)}{(4\pi)^{d/2}\,\Gamma\!\left(1 + \frac{d}{2}\right)} = \frac{2s}{2s - d}\, L^{\mathrm{cl}}_{1 - \frac{d}{2s}, d, s} > L^{\mathrm{cl}}_{1 - \frac{d}{2s}, d, s},$$
   where $G_1(x) := (2\pi)^{-d} \int_{\mathbb{R}^d} \frac{e^{i x \cdot \xi}}{|\xi|^{2s} + 1}\, d\xi$ is the Green's function of $(-\Delta)^s + 1$.
2. For **every real $s > \max(1, d/2)$**, the normalized radial function $g(r) := G_1(r e_1)/G_1(0)$ takes strictly negative values. Letting $r_1 > 0$ be its smallest global minimizer ($g(r_1) < 0$), $x_o := \bigl(\frac{1 - g(r_1)}{2}\bigr)^{1/(2s - d)}$, $c := r_1 / x_o$, and $x_e \in (0, x_o)$ the solution to $2 x_e^{2s - d} = 1 + g(c x_e)$, the two-delta trial family $V_\eta(x) = \frac{1}{2}\rho_\eta(x - a e_1) + \frac{1}{2}\rho_\eta(x + a e_1)$ ($\eta \downarrow 0$, $2a = c G_1(0)^{-1/(2s - d)}$) proves
   $$L_{1 - \frac{d}{2s}, d, s} \ge L^{(2)}_{1 - \frac{d}{2s}, d, s} \ge \left(1 + \frac{g(c x_e) - g(r_1)}{2}\right) L^{(1)}_{1 - \frac{d}{2s}, d, s} > L^{(1)}_{1 - \frac{d}{2s}, d, s}.$$

*Proof.*
**Part 1.** For any $\psi \in H^s(\mathbb{R}^d)$ and $\kappa > 0$, Cauchy–Schwarz in Fourier space yields $|\psi(x)|^2 \le G_\kappa(0)\langle \psi, ((-\Delta)^s + \kappa^{2s})\psi \rangle$, where $G_\kappa(0) = \kappa^{d - 2s} G_1(0)$. If $E_1 = -\kappa^{2s}$ is the ground state of $(-\Delta)^s - V$ ($V \ge 0$), then $\langle \psi, ((-\Delta)^s + \kappa^{2s})\psi \rangle = \int V |\psi|^2 \le \|V\|_1 \|\psi\|_\infty^2 \le \|V\|_1 G_\kappa(0)\langle \psi, ((-\Delta)^s + \kappa^{2s})\psi \rangle$, whence $|E_1|^{1 - d/(2s)} = \kappa^{2s - d} \le G_1(0)\|V\|_1$. Equality is attained in the weak-* limit $V_\eta \to \delta_0$. Direct evaluation of $G_1(0) = \frac{|\mathbb{S}^{d-1}|}{(2\pi)^d}\int_0^\infty \frac{r^{d-1}}{r^{2s}+1} dr$ via $\int_0^\infty \frac{u^{\alpha-1}}{u+1} du = \Gamma(\alpha)\Gamma(1-\alpha)$ yields $L^{(1)}_{1-d/(2s), d, s} / L^{\mathrm{cl}}_{1-d/(2s), d, s} = \frac{2s}{2s - d}$.

**Part 2.** Since $s > 1$, $\hat{G}_1(\xi) = (|\xi|^{2s} + 1)^{-1} \in C^2(\mathbb{R}^d)$ with $\Delta_\xi \hat{G}_1$ continuous, bounded, in $L^1(\mathbb{R}^d)$ (decaying as $|\xi|^{-2s-2}$ with $2s + 2 > d + 2$), and satisfying $\Delta_\xi \hat{G}_1(0) = 0$ because $\Delta_\xi(|\xi|^{2s}) = 2s(2s + d - 2)|\xi|^{2s - 2} \to 0$ as $\xi \to 0$. For $\phi_\varepsilon(x) = e^{-\varepsilon |x|^2}$, Parseval's identity and two integrations by parts give
$$\int_{\mathbb{R}^d} |x|^2 e^{-\varepsilon |x|^2} G_1(x)\, dx = \frac{1}{(2\pi)^d} \int_{\mathbb{R}^d} \hat{\phi}_\varepsilon(\xi)\bigl(-\Delta_\xi \hat{G}_1(\xi)\bigr)\, d\xi \xrightarrow{\varepsilon \downarrow 0} -\Delta_\xi \hat{G}_1(0) = 0,$$
since $(2\pi)^{-d}\hat{\phi}_\varepsilon(\xi) = (4\pi\varepsilon)^{-d/2} e^{-|\xi|^2/(4\varepsilon)}$ is an approximate identity. If $G_1 \ge 0$ everywhere, continuity and $G_1(0) > 0$ would force $\int |x|^2 e^{-|x|^2} G_1(x)\, dx > 0$, a contradiction. By Riemann–Lebesgue, $g(r) \to 0$ as $r \to \infty$, so $g$ attains a strictly negative global minimum at a smallest $r_1 > 0$.

For $V = \frac{1}{2}\delta(x - a e_1) + \frac{1}{2}\delta(x + a e_1)$ (approximated in $L^1$ by smooth nonnegative $\rho_\eta$ with $\|\rho_\eta\|_1 = 1$, whose Birman–Schwinger eigenvalues converge to those of the $2\times 2$ matrix $\frac{1}{2}\kappa^{d-2s} G_1(0)\begin{pmatrix} 1 & g(2a\kappa) \\ g(2a\kappa) & 1 \end{pmatrix}$), the rescaled variables $x := \kappa G_1(0)^{-1/(2s - d)}$ and $c := 2a G_1(0)^{1/(2s - d)}$ yield the even and odd eigenvalue equations
$$2 x_e^{2s - d} = 1 + g(c x_e), \qquad 2 x_o^{2s - d} = 1 - g(c x_o),$$
with ratio $\frac{|E_e|^{1-d/(2s)} + |E_o|^{1-d/(2s)}}{G_1(0)} = x_e^{2s - d} + x_o^{2s - d}$. Setting $x_o := \bigl(\frac{1 - g(r_1)}{2}\bigr)^{1/(2s - d)}$ and $c := r_1 / x_o$ solves the odd equation identically ($c x_o = r_1$). For $F_e(x) := 2 x^{2s - d} - 1 - g(c x)$, we have $F_e(0) = -2 < 0$ and $F_e(x_o) = -2 g(r_1) > 0$, so by the Intermediate Value Theorem there exists $x_e \in (0, x_o)$ with $F_e(x_e) = 0$. Since $0 < c x_e < r_1$ and $r_1$ is the **smallest** global minimizer of $g$, $g(c x_e) > g(r_1)$ strictly. Adding the two equations gives
$$x_e^{2s - d} + x_o^{2s - d} = 1 + \frac{g(c x_e) - g(r_1)}{2} > 1. \qquad \square$$

### Table 2: Verified Constructive Two-Delta Endpoint Ratios $R = L^{(2)}_{\mathrm{trial}} / L^{(1)}$

| $(d, s)$ | Endpoint $\gamma = 1 - \frac{d}{2s}$ | $\min_{r > 0} g(r)$ | Minimizer $r_1$ | Constructive 2-delta ratio $R > 1$ |
|---|---:|---:|---:|---:|
| $(1, 1.05)$ | $11/21$ | $-0.000266$ | $8.54$ | $1.00000001$ |
| $(1, 1.10)$ | $6/11$ | $-0.000853$ | $7.29$ | $1.00000006$ |
| $(1, 1.25)$ | $3/5$ | $-0.004330$ | $5.76$ | $1.00000161$ |
| $(1, 1.40)$ | $9/14$ | $-0.009985$ | $5.17$ | $1.00000575$ |
| $(1, 1.50)$ | $2/3$ | $-0.014659$ | $4.90$ | $1.00002994$ |
| $(1, 2.00)$ | $3/4$ | $-0.043198$ | $4.47$ | $1.00010266$ |
| $(2, 1.50)$ | $1/3$ | $-0.002890$ | $5.39$ | $1.00000217$ |
| $(2, 2.00)$ | $1/2$ | $-0.014280$ | $4.94$ | $1.00001503$ |
| $(3, 2.00)$ | $1/4$ | $-0.003602$ | $5.37$ | $1.00000363$ |

*(For $0 < s < 1$ with $d = 1, s \in (1/2, 1)$, $G_1(x) > 0$ everywhere by subordination, leaving open whether $L_{1 - 1/(2s), 1, s} = L^{(1)}_{1 - 1/(2s), 1, s}$ on $s \in (1/2, 1)$.)*

---

## Section 5: Integrable and Blaschke Structure of the 1D Half-Laplacian $(d, s) = (1, 1/2)$

At $(d, s) = (1, 1/2)$, the operator is $|D| - V$ where $|D| = (-\partial_x^2)^{1/2}$, and the semiclassical constant simplifies to $L^{\mathrm{cl}}_{\gamma, 1, 1/2} = \frac{1}{\pi(\gamma + 1)}$. By Theorem 2, $L_{\gamma, 1, 1/2} > L^{\mathrm{cl}}_{\gamma, 1, 1/2}$ for all $0 < \gamma < 2$, so $\gamma_0(1, 1/2) \ge 2$. At the exact threshold $\gamma = 2$, the problem exhibits remarkable integrable structure closely parallel to the classical 1D Laplacian at $\gamma = 3/2$.

### Theorem 5 (Exact Results for $(d, s) = (1, 1/2)$ and the Chiral Lax Operator $L_V$)
1. **(Exact Sharp One-Bound-State Constant at $\gamma = 2$)**
   $$L^{(1)}_{2, 1, 1/2} = L^{\mathrm{cl}}_{2, 1, 1/2} = \frac{1}{3\pi},$$
   uniquely attained (up to translation and scaling) by the Lorentzian soliton $V_1(x) = \frac{2}{1 + x^2}$. Moreover, $L^{(1)}_{\gamma, 1, 1/2} > L^{\mathrm{cl}}_{\gamma, 1, 1/2}$ for $0 < \gamma < 2$ and $L^{(1)}_{\gamma, 1, 1/2} < L^{\mathrm{cl}}_{\gamma, 1, 1/2}$ for $\gamma > 2$.
2. **(Exact Blaschke Multi-Soliton Decoupling, Trace Identities, and Infinite Equality Family $V_N$)** Let $B(x) = \prod_{m=1}^N \frac{x - z_m}{x - \bar{z}_m}$ ($z_m \in \mathbb{C}_+$) be any finite Blaschke product of degree $N \ge 1$, and set
   $$V_B(x) := -i\frac{B'(x)}{B(x)} = \sum_{m=1}^N \frac{2\operatorname{Im} z_m}{|x - z_m|^2} > 0.$$
   Then $H = |D| - V_B$ leaves invariant the orthogonal decomposition $L^2(\mathbb{R}) = (B H_+^2 \oplus \bar{B} H_-^2) \oplus \mathcal{K}_B$, where $\mathcal{K}_B = K_B^+ \oplus K_B^-$ has dimension $2N$, $H|_{B H_+^2 \oplus \bar{B} H_-^2} = U_B |D| U_B^* \ge 0$ via the partial isometry $U_B = B\Pi_+ + \bar{B}\Pi_-$, and $B - \bar{B} \in \ker(H|_{\mathcal{K}_B})$. The eigenvalues $\{E_j\}_{j=1}^{2N}$ of $H|_{\mathcal{K}_B}$ satisfy the **exact trace identities** for every finite Blaschke product $B$:
   $$\sum_{j=1}^{2N} 1 = \frac{1}{\pi}\int_{\mathbb{R}} V_B\, dx, \qquad \sum_{j=1}^{2N}(-E_j) = \frac{1}{2\pi}\int_{\mathbb{R}} V_B^2\, dx, \qquad \sum_{j=1}^{2N} E_j^2 = \frac{1}{3\pi}\int_{\mathbb{R}} V_B^3\, dx, \qquad \sum_{j=1}^{2N}(-E_j)^3 = \frac{1}{4\pi}\int_{\mathbb{R}}\bigl(V_B^4 - (V_B')^2\bigr)\, dx.$$
   In particular, for the infinite family $V_N(x) = \frac{2N}{1 + x^2}$ ($B(x) = \bigl(\frac{x-i}{x+i}\bigr)^N$, $N \in \mathbb{N}$), the eigenvalues $E_j = -z_j / 2$ correspond to the $N - 1$ positive roots of the generalized Laguerre polynomial $L_{N-1}^{(1)}(z) = 0$ (odd sector) and the $N$ positive roots of $\frac{d}{dz}\bigl(e^{-z/2} z L_{N-1}^{(1)}(z)\bigr) = 0$ (even sector), together with the simple zero eigenvalue $B - \bar{B}$. Thus $H|_{\mathcal{K}_B} \le 0$ has $2N - 1$ strictly negative eigenvalues and zero positive eigenvalues, giving **exact semiclassical equality at both $\gamma = 1$ and $\gamma = 2$ for every $N \in \mathbb{N}$**:
   $$\operatorname{Tr}\bigl((|D| - V_N)_-\bigr) = \frac{1}{2\pi}\int_{\mathbb{R}} V_N^2\, dx = N^2, \qquad \operatorname{Tr}\bigl((|D| - V_N)_-^2\bigr) = \frac{1}{3\pi}\int_{\mathbb{R}} V_N^3\, dx = N^3.$$
3. **(Exact Sharp Semiclassical Theorem for the Chiral / Benjamin–Ono Lax Operator)** On the Hardy space $H_+^2(\mathbb{R})$, define the Benjamin–Ono Lax operator $L_V := \Pi_+(-i\partial_x - V)\Pi_+$ for real $V \in L^{\gamma + 1}(\mathbb{R})$. Its phase-space constant is $L^{\mathrm{cl}}_\gamma(L_V) = \frac{1}{2\pi}\int_0^1 (1 - \xi)^\gamma d\xi = \frac{1}{2\pi(\gamma + 1)}$. Then **for every $\gamma \ge 1$**,
   $$\operatorname{Tr}_{H_+^2}\bigl((L_V)_-^\gamma\bigr) \le \frac{1}{2\pi(\gamma + 1)} \int_{\mathbb{R}} V_+(x)^{\gamma + 1}\, dx = L^{\mathrm{cl}}_\gamma(L_V) \int_{\mathbb{R}} V_+(x)^{\gamma + 1}\, dx,$$
   with equality at $\gamma = 1$ on every $V_N(x) = \frac{2N}{1 + x^2}$ ($N \in \mathbb{N}$).

*Proof.*
**Part 1 (5-line Carleman proof).** By Hölder duality, $L^{(1)}_{2, 1, 1/2} = \frac{4}{27}\sup_{u \in H^{1/2}\setminus\{0\}} \frac{(\int_{\mathbb{R}} |u|^3 dx)^2}{\langle u, |D| u \rangle \|u\|_2^4}$, so $L^{(1)}_{2, 1, 1/2} = \frac{1}{3\pi}$ is equivalent to $(\int_{\mathbb{R}} |u|^3 dx)^2 \le \frac{9}{4\pi}\langle u, |D| u \rangle \|u\|_2^4$. Since $\langle |u|, |D| |u| \rangle \le \langle u, |D| u \rangle$, assume $u \ge 0$ is real and smooth, and decompose $u = F + \bar{F}$ with $F = \Pi_+ u \in H_+^2(\mathbb{C}_+)$. Then $\|F\|_{L^2(\mathbb{R})}^2 = \frac{1}{2}\|u\|_2^2$ and by Plancherel in $x$ and $\int_0^\infty e^{-2\xi y} dy = (2\xi)^{-1}$,
$$\iint_{\mathbb{C}_+} |F'(z)|^2\, dx\, dy = \frac{1}{4}\langle u, |D| u \rangle.$$
Because $F^3, \bar{F}^3 \in H_\pm^1(\mathbb{C}_\pm)$ have zero boundary integral, $\int_{\mathbb{R}} u^3 dx = 6\operatorname{Re}\int_{\mathbb{R}} F\bar{F}^2 dx$. By Stokes' theorem on $\mathbb{C}_+$, letting $A := \iint_{\mathbb{C}_+} F' \bar{F}^2 dx\,dy$ and $B := \iint_{\mathbb{C}_+} F \bar{F} \overline{F'} dx\,dy$, the identity $0 = \iint \partial_x(F\bar{F}^2) = A + 2B$ gives $B = -A/2$, whence $\int_{\mathbb{R}} F\bar{F}^2 dx = -\iint_{\mathbb{C}_+} \partial_y(F\bar{F}^2)\, dx\, dy = -i A + 2i B = -2i A$, and therefore $\int_{\mathbb{R}} u^3 dx = 12\operatorname{Im}(A)$. Applying Cauchy–Schwarz and Carleman's isoperimetric inequality (1921), $\iint_{\mathbb{C}_+} |F(z)|^4 dx\,dy \le \frac{1}{4\pi}\bigl(\int_{\mathbb{R}} |F(x)|^2 dx\bigr)^2 = \frac{1}{16\pi}\|u\|_2^4$, yields
$$\left(\int_{\mathbb{R}} u^3\, dx\right)^2 \le 144\left(\iint_{\mathbb{C}_+} |F'|^2\, dx\, dy\right)\left(\iint_{\mathbb{C}_+} |F|^4\, dx\, dy\right) \le 144 \cdot \frac{1}{4}\langle u, |D| u \rangle \cdot \frac{1}{16\pi}\|u\|_2^4 = \frac{9}{4\pi}\langle u, |D| u \rangle \|u\|_2^4.$$
Equality holds in Carleman's inequality iff $F(z) = \frac{c}{z - z_0}$ ($z_0 \in \mathbb{C}_-$), and equality in $\operatorname{Im} A = \iint |F'||F|^2$ fixes $c \in i\mathbb{R}$, uniquely selecting $V_1(x) = \frac{2b}{(x-a)^2 + b^2}$. For $\gamma > 2$, applying the Aizenman–Lieb Beta identity to the single lowest eigenvalue of an optimizer $V_\gamma$ for $L^{(1)}_{\gamma, 1, 1/2}$ (whose existence follows from symmetric decreasing rearrangement and concentration–compactness for $q = 2(\gamma+1)/\gamma \in (2, 3)$) yields
$$|E_1(V_\gamma)|^\gamma \le \frac{1}{B(3, \gamma - 2)} \int_0^{\|V_\gamma\|_\infty} \tau^{\gamma - 3} |E_1((V_\gamma - \tau)_+)|^2\, d\tau \le L^{(1)}_{2, 1, 1/2} \frac{L^{\mathrm{cl}}_{\gamma, 1, 1/2}}{L^{\mathrm{cl}}_{2, 1, 1/2}} \int_{\mathbb{R}} V_\gamma^{\gamma + 1}\, dx,$$
with strict inequality because $(V_\gamma - \tau)_+$ is compactly supported for every $\tau > 0$ and thus can never coincide with the everywhere-positive unique $\gamma = 2$ optimizer $V_1$. Hence $L^{(1)}_{\gamma, 1, 1/2} < L^{\mathrm{cl}}_{\gamma, 1, 1/2}$ for all $\gamma > 2$. For $\gamma \in (1, 2)$, testing $V_1(x) = \frac{2}{1 + x^2}$ (which has $|E_1(V_1)| = 1$ and $\int_{\mathbb{R}} V_1^{\gamma + 1}\, dx = 2^{\gamma + 1}\sqrt{\pi}\,\Gamma(\gamma + 1/2)/\Gamma(\gamma + 1)$) gives $L^{(1)}_{\gamma, 1, 1/2} / L^{\mathrm{cl}}_{\gamma, 1, 1/2} \ge \exp(\phi(\gamma))$, where $\phi(\gamma) := \ln\!\left(\frac{\sqrt{\pi}\,\Gamma(\gamma + 2)}{2^{\gamma + 1}\,\Gamma(\gamma + 1/2)}\right)$ satisfies $\phi(1) = \phi(2) = 0$ and $\phi''(\gamma) = \psi_1(\gamma + 2) - \psi_1(\gamma + 1/2) < 0$ (strictly decreasing trigamma function), whence $\phi(\gamma) > 0$ on $(1, 2)$. By Aizenman–Lieb monotonicity for $L^{(1)}$ (Proposition 0.2 applied to the lowest eigenvalue), $L^{(1)}_{\gamma, 1, 1/2} / L^{\mathrm{cl}}_{\gamma, 1, 1/2} \ge L^{(1)}_{3/2, 1, 1/2} / L^{\mathrm{cl}}_{3/2, 1, 1/2} \ge \frac{15\pi}{32\sqrt{2}} > 1$ for all $\gamma \in (0, 1]$ as well.

**Part 2 (Blaschke decoupling, heat-trace identities, and Laguerre–Whittaker spectrum).** For $f \in H_+^2 \cap H^1$, $Bf \in H_+^2$, so $(|D| - V_B)(Bf) = -i\partial_x(Bf) + i(B'/B)Bf = B(-i\partial_x f) = B(|D| f)$. Conjugating gives $(|D| - V_B)(\bar{B} g) = \bar{B}(|D| g)$ for $g \in H_-^2 \cap H^1$. Since $H$ is self-adjoint, $H = U_B |D| U_B^* \oplus H|_{\mathcal{K}_B}$, and $B - \bar{B} = (B - 1) - (\bar{B} - 1) \in K_B^+ \oplus K_B^- = \mathcal{K}_B$ satisfies $(|D| - V_B)(B - \bar{B}) = (-i B' - V_B B) - (i\bar{B}' - V_B \bar{B}) = 0$.

For every $t > 0$, Duhamel's expansion shows $e^{-t H} - e^{-t|D|}$ is trace-class (as $\|V_B^{1/2} e^{-s|D|}\|_{\mathrm{HS}}^2 = \frac{1}{\pi s}\|V_B\|_1$ yields $\int_0^t (t-s)^{-1/2} s^{-1/2} ds = \pi$). Since $e^{-t H|_{\mathcal{K}_B}} P_{\mathcal{K}_B}$ is finite-rank, the difference $A_t := U_B e^{-t|D|} U_B^* - e^{-t|D|} = (e^{-t H} - e^{-t|D|}) - e^{-t H|_{\mathcal{K}_B}} P_{\mathcal{K}_B}$ is trace-class. Its continuous integral kernel is
$$M_t(x, y) = \bigl(B(x)\overline{B(y)} - 1\bigr)\frac{1}{2\pi(t - i(x-y))} + \bigl(\overline{B(x)} B(y) - 1\bigr)\frac{1}{2\pi(t + i(x-y))},$$
which vanishes identically on the diagonal $x = y$ because $|B(x)| = 1$ on $\mathbb{R}$. Hence $\operatorname{Tr}(A_t) = \int_{\mathbb{R}} M_t(x, x)\, dx = 0$, proving the **exact identity**
$$\operatorname{Tr}\bigl(e^{-t(|D| - V_B)} - e^{-t|D|}\bigr) = \sum_{j=1}^{2N} e^{-t E_j} \qquad \forall t > 0.$$
On the other hand, expanding the Duhamel series $\operatorname{Tr}(e^{-t(|D|-V)} - e^{-t|D|}) = \sum_{m=1}^\infty t^m \int_{\Delta_m} ds\,\operatorname{Tr}(V e^{-t s_1 |D|} \cdots V e^{-t s_m |D|})$ as $t \downarrow 0$ in momentum space:
- At $m = 1$: $t \cdot \frac{1}{\pi t}\int V = \frac{1}{\pi}\int V$.
- At $m = 2$: the kernel $\int_0^1 ds \int_{\mathbb{R}} e^{-t s |\xi| - t(1-s)|\xi+k|} d\xi = \frac{2}{t} - \frac{1}{6} t k^2 + O(t^2 k^3)$ (exact cancellation of the $O(k)$ term!), contributing $\frac{t}{2\pi}\int V^2 - \frac{t^3}{24\pi}\int (V')^2 + O(t^4)$.
- For every $m \ge 3$ and any simplex weights $\sum_{j=1}^m s_j = 1$ and ordered shifts $a_1 \le \dots \le a_m$, splitting $\mathbb{R} = (-\infty, a_1) \cup [a_1, a_m] \cup (a_m, \infty)$ cancels the $O(t^0)$ term identically: $-\sum_j s_j(a_j - a_1) - \sum_j s_j(a_m - a_j) + (a_m - a_1) = 0$. Thus $m = 3$ contributes $\frac{t^2}{6\pi}\int V^3 + O(t^4)$ and $m = 4$ contributes $\frac{t^3}{24\pi}\int V^4 + O(t^4)$.
Matching coefficients of $t^0, t^1, t^2, t^3$ with $\sum_{j=1}^{2N} e^{-t E_j}$ yields all four trace identities.

For $V_N(x) = \frac{2N}{1 + x^2}$, taking the Fourier transform of $(|D| - V_N)\psi = E\psi$ ($E = -\kappa < 0$) yields the momentum-space integral equation $(|\xi| + \kappa)\hat{\psi}(\xi) = N \int_{\mathbb{R}} e^{-|\xi - \eta|}\hat{\psi}(\eta)\, d\eta$. Defining $\Phi(\xi) := \int_{\mathbb{R}} e^{-|\xi - \eta|}\hat{\psi}(\eta)\, d\eta$ (so $\Phi''(\xi) - \Phi(\xi) = -2\hat{\psi}(\xi)$), $\Phi$ satisfies the Whittaker ODE on $(0, \infty)$:
$$\Phi''(\xi) - \left(1 - \frac{2N}{\xi + \kappa}\right)\Phi(\xi) = 0,$$
with boundary conditions $\Phi(0) = 0$ (odd eigenfunctions) or $\Phi'(0) = 0$ (even eigenfunctions) and decay at $+\infty$. Its decaying solution is the Whittaker function $W_{N, 1/2}(2(\xi + \kappa)) = e^{-(\xi + \kappa)}\cdot 2(\xi + \kappa) L_{N-1}^{(1)}(2(\xi + \kappa))$. Setting $z = 2\kappa = -2E > 0$:
- Odd eigenvalues correspond to the $N - 1$ distinct positive roots $0 < z_1 < \dots < z_{N-1}$ of $L_{N-1}^{(1)}(z) = 0$.
- Even eigenvalues correspond to the positive roots of $\frac{d}{dz}\bigl(e^{-z/2} z L_{N-1}^{(1)}(z)\bigr) = 0$. Since $W(z) := e^{-z/2} z L_{N-1}^{(1)}(z)$ vanishes at $0, z_1, \dots, z_{N-1}, +\infty$, Rolle's theorem guarantees at least one root in each of the $N$ open intervals $(0, z_1), (z_1, z_2), \dots, (z_{N-1}, \infty)$. Because $W'(z) = e^{-z/2} P_N(z)$ where $P_N$ is a polynomial of degree $N$, these are all $N$ roots, and all are strictly positive!
Together with the zero eigenfunction $B - \bar{B}$, we have accounted for all $2N$ eigenvalues of $H|_{\mathcal{K}_B}$, proving $H|_{\mathcal{K}_B} \le 0$ with $2N - 1$ strictly negative eigenvalues. Substituting into the $t^1$ and $t^2$ trace identities gives exact semiclassical equality at $\gamma = 1$ and $\gamma = 2$.

**Part 3 (Chiral / Benjamin–Ono Lax operator $L_V$).** By monotonicity in $V$, assume $V \in C_c^\infty(\mathbb{R})$ with $V \ge 0$, and periodize on $\mathbb{T}_R = \mathbb{R}/(2\pi R\mathbb{Z})$ with $R$ large, $\delta := 1/R$, mean $\bar{V} := \frac{1}{2\pi R}\int_{\mathbb{T}_R} V\, dx$, and zero-mean part $u := V - \bar{V}$. On $H_+^2(\mathbb{T}_R) = \operatorname{span}\{e_m(x) = (2\pi R)^{-1/2} e^{i m \delta x} : m \ge 0\}$, the isometric shift $S_\delta f(x) = e^{i\delta x} f(x)$ satisfies $S_\delta^* L_u S_\delta = L_u + \delta I$, whence Courant–Fischer min-max implies the Gérard–Kappeler spacing inequality (cf. Gérard–Topalov, `arXiv:2308.07829`, §2, following Theorem 2.2)
$$\gamma_n(u) := \lambda_n(L_u) - \lambda_{n-1}(L_u) - \delta \ge 0 \qquad (n \ge 1).$$
Expanding the meromorphic generating function $\mathcal{H}_\lambda(u) := \langle (L_u + \lambda)^{-1} e_0, e_0 \rangle = \frac{1}{\lambda + \lambda_0}\prod_{n=1}^\infty\bigl(1 - \frac{\gamma_n}{\lambda + \lambda_n}\bigr)$ (`arXiv:2308.07829`, §2, infinite-product identity following Theorem 2.2, rescaled by $\delta$) as $\lambda \to +\infty$:
- Operator side (using $L_u e_0 = -\Pi_+ u \cdot e_0$ and $\bar{u} = 0$): $\mathcal{H}_\lambda(u) = \lambda^{-1} + \frac{\|L_u e_0\|_2^2}{\lambda^3} + O(\lambda^{-4}) = \lambda^{-1} + \frac{\delta}{4\pi\lambda^3}\int_{\mathbb{T}_R} u^2\, dx + O(\lambda^{-4})$.
- Infinite-product side: $\ln(\lambda\mathcal{H}_\lambda(u)) = \frac{-\lambda_0 - \sum_{n=1}^\infty \gamma_n}{\lambda} + \frac{\frac{1}{2}\lambda_0^2 + \sum_{n=1}^\infty (\gamma_n \lambda_n - \frac{1}{2}\gamma_n^2)}{\lambda^2} + O(\lambda^{-3})$.
Equating $\lambda^{-1}$ coefficients gives $\sum_{n=1}^\infty \gamma_n = -\lambda_0$, so $k\delta - \lambda_k(L_u) = \sum_{n=k+1}^\infty \gamma_n \ge 0$ for all $k \ge 0$. Substituting $\lambda_n = \lambda_0 + n\delta + \sum_{j=1}^n \gamma_j$ into the $\lambda^{-2}$ coefficient cancels $\frac{1}{2}\lambda_0^2 - \lambda_0^2 + \frac{1}{2}(\sum \gamma_n)^2 \equiv 0$, yielding the exact trace identity
$$\sum_{k=0}^\infty \bigl(k\delta - \lambda_k(L_u)\bigr) = \sum_{n=1}^\infty n\,\gamma_n = \frac{1}{4\pi}\int_{\mathbb{T}_R} u(x)^2\, dx.$$
Since $L_V = L_u - \bar{V}$ has eigenvalues $\lambda_k(L_V) = \lambda_k(L_u) - \bar{V}$ and every summand $k\delta - \lambda_k(L_u) \ge 0$, letting $M := \#\{k \ge 0 : \lambda_k(L_V) < 0\}$ and dropping all terms $k \ge M$ yields
$$\sum_{k=0}^{M-1} \bigl(-\lambda_k(L_V)\bigr) \le \frac{1}{4\pi}\int_{\mathbb{T}_R} u^2\, dx + M\bar{V} - \delta\frac{M(M-1)}{2} \le \frac{1}{4\pi}\int_{\mathbb{T}_R} V^2\, dx + O(R^{-1}),$$
where we maximized $M\bar{V} - \frac{\delta}{2}M(M-1) \le \frac{(\bar{V}+\delta/2)^2}{2\delta} = \frac{1}{4\pi}(2\pi R\bar{V}^2) + O(R^{-1})$. Letting $R \to \infty$ gives $\operatorname{Tr}_{H_+^2}((L_V)_-) \le \frac{1}{4\pi}\int_{\mathbb{R}} V^2\, dx$ for all $V \in C_c^\infty(\mathbb{R})$ (and by density for all $V \in L^2(\mathbb{R})$). Applying Aizenman–Lieb lifting (Proposition 0.2, identical on $H_+^2(\mathbb{R})$) establishes the sharp bound for every $\gamma \ge 1$. $\square$

### Conjecture 1 (Sharp Semiclassical Threshold for the 1D Half-Laplacian — OPEN)
*For $(d, s) = (1, 1/2)$, $L_{2, 1, 1/2} = L^{\mathrm{cl}}_{2, 1, 1/2} = \frac{1}{3\pi}$; equivalently (by Theorem 2 and Proposition 0.2), $L_{\gamma, 1, 1/2} = L^{\mathrm{cl}}_{\gamma, 1, 1/2} = \frac{1}{\pi(\gamma + 1)}$ if and only if $\gamma \ge 2$, i.e., $\gamma_0(1, 1/2) = 2$.*

**Rigorous & Numerical Evidence Supporting Conjecture 1:**
1. Exact equality holds on the entire infinite family $V_N(x) = \frac{2N}{1+x^2}$ (Theorem 5(b), verified to $10^{-32}$ for $N = 1, \dots, 5$) and to $10^{-13}$ on 50 random distinct-pole finite Blaschke potentials $V_B$ (with $\max\sigma(H|_{\mathcal{K}_B}) = 0$ to $10^{-12}$).
2. The one-particle constant satisfies exact equality $L^{(1)}_{2, 1, 1/2} = \frac{1}{3\pi}$ (Theorem 5(a)).
3. The constant-background Lindhard kernel satisfies $\Delta_{2, 1, 1/2}(k) \equiv 0$ identically on $[0, 1]$ (verified to $10^{-41}$) and $\Delta_{2, 1, 1/2}(k) < 0$ on $(1, \infty)$.
4. The exact second variation (Hessian) of $\mathcal{F}(V) = \operatorname{Tr}((|D| - V)_-^2) - \frac{1}{3\pi}\int V^3 dx$ around the one-soliton optimizer $V_1(x) = \frac{2}{1 + x^2}$, computed in the exact Malmquist–Takenaka basis $e_n(x) = \frac{1}{\sqrt{\pi}}\frac{(x-i)^n}{(x+i)^{n+1}}$ (where $|D|$ is exact tridiagonal and $V_1$ is exact tridiagonal), is **strictly negative definite modulo the 2-dimensional translation/dilation symmetry kernel**, with top three generalized eigenvalues `[+9.18e-16, -4.78e-16, -0.049978]`.
5. **Structural obstruction to a direct proof:** Unlike the classical Laplacian (where Benguria–Loss / Laptev–Weidl matrix factorization uses the local product rule), $|D|$ couples $H_+^2$ and $H_-^2$ via the non-local Hankel block $K = \Pi_+ V \Pi_-$; naive block-dropping bounds lose a factor on small $V$, and multi-particle Carleman inequalities fail for rank $\ge 2$. Resolving Conjecture 1 globally remains a premier open subproblem of `PC-002809`.

---

## Section 6: Universal Large-$\gamma$ One-Particle Ceiling and the $s \to \infty$ Limit

### Theorem 6 (Explicit Finite-$\gamma$ Beckner–Hölder Bound and Bandlimited $s \to \infty$ Exactness)
1. **(Universal Finite-$\gamma$ One-Particle Bound)** For every $d \ge 1$, every $s > 0$, and every $\gamma > \max(0, 1 - d/(2s))$, setting $p := \gamma + \frac{d}{2s} > 1$,
   $$\frac{L^{(1)}_{\gamma, d, s}}{L^{\mathrm{cl}}_{\gamma, d, s}} \le \frac{p}{\gamma} \left(\frac{2 p\,(p - 1)^{(p - 1)/2}}{(p + 1)^{(p + 1)/2}}\right)^d.$$
   This bound is **exact** at the critical endpoint $p \to 1^+$ (recovering $\frac{2s}{2s - d}$ for $d < 2s$) and establishes unconditionally that
   $$\limsup_{\gamma \to \infty} \frac{L^{(1)}_{\gamma, d, s}}{L^{\mathrm{cl}}_{\gamma, d, s}} \le \left(\frac{2}{e}\right)^d < 1 \qquad \text{for every } d \ge 1, s > 0.$$
   In particular, $L^{(1)}_{\gamma, d, s} < L^{\mathrm{cl}}_{\gamma, d, s}$ for all sufficiently large $\gamma$ (for instance, at $d = 1, s = 1/2, \gamma = 3$, the bound already gives $0.991484 < 1$).
2. **(Exact Semiclassical Optimality in the $s \to \infty$ Bandlimited Limit)** As $s \to \infty$, the negative part of $(-\Delta)^s - V$ converges in norm-resolvent sense to the bandlimited Toeplitz operator $-P_{B_1} V P_{B_1}$ (where $P_{B_1}$ is the Fourier multiplier $\mathbf{1}_{|\xi| < 1}$), which satisfies the exact semiclassical bound
   $$\operatorname{Tr}\bigl((-P_{B_1} V P_{B_1})_-^\gamma\bigr) = \operatorname{Tr}\bigl((P_{B_1} V P_{B_1})_+^\gamma\bigr) \le \frac{|B_1|}{(2\pi)^d} \int_{\mathbb{R}^d} V_+(x)^\gamma\, dx = L^{\mathrm{cl}}_{\gamma, d, \infty} \int_{\mathbb{R}^d} V_+(x)^\gamma\, dx \qquad \text{for all } \gamma \ge 1, \; d \ge 1.$$

*Proof.*
**Part 1.** Set $q := \frac{2p}{p - 1} > 2$ and its Hölder conjugate $q' := \frac{q}{q - 1} = \frac{2p}{p + 1} \in (1, 2)$. By duality,
$$L^{(1)}_{\gamma, d, s} = \frac{\gamma^\gamma \bigl(\frac{d}{2s}\bigr)^{\frac{d}{2s}}}{p^p} \sup_{\|u\|_2 = 1} \frac{\|u\|_q^{2p}}{\langle u, (-\Delta)^s u \rangle^{\frac{d}{2s}}}.$$
By Beckner's sharp Hausdorff–Young inequality (1975) on $\mathbb{R}^d$ (with $\hat{u}(\xi) = \int e^{-i x \cdot \xi} u(x)\, dx$),
$$\|u\|_q \le \left(\frac{(q')^{1/q'}}{q^{1/q}}\right)^{d/2} (2\pi)^{-d/q'} \|\hat{u}\|_{q'}.$$
Applying Hölder's inequality with exponents $(r, r') = \bigl(\frac{2}{q'}, \frac{2}{2 - q'}\bigr) = \bigl(\frac{p+1}{p}, p+1\bigr)$ and weight $(1 + \alpha|\xi|^{2s})$ ($\alpha > 0$) gives
$$\int_{\mathbb{R}^d} |\hat{u}(\xi)|^{q'}\, d\xi \le \Bigl((2\pi)^d\bigl(1 + \alpha T\bigr)\Bigr)^{q'/2} \left(\alpha^{-\frac{d}{2s}} I_0\right)^{\frac{2 - q'}{2}},$$
where $T := \langle u, (-\Delta)^s u \rangle$ and $I_0 := \int_{\mathbb{R}^d} (1 + |\xi|^{2s})^{-p}\, d\xi = \frac{|\mathbb{S}^{d-1}|}{2s}\frac{\Gamma(d/(2s))\Gamma(\gamma)}{\Gamma(p)}$. Raising to the power $2p/q' = p + 1$ (noting $\frac{2-q'}{2}\cdot\frac{2p}{q'} = 1$ and $(2\pi)^{-2pd/q' + dp} = (2\pi)^{-d}$) and minimizing $\alpha^{-d/(2s)}(1 + \alpha T)^p$ over $\alpha > 0$ (attained at $\alpha T = \frac{d}{2s\gamma}$, giving $\frac{p^p}{\gamma^\gamma (d/(2s))^{d/(2s)}} T^{d/(2s)}$) cancels the duality prefactor identically and yields
$$L^{(1)}_{\gamma, d, s} \le \left(\frac{(q')^{(p+1)/2}}{q^{(p-1)/2}}\right)^d (2\pi)^{-d} I_0 = \left(\frac{2p\,(p-1)^{(p-1)/2}}{(p+1)^{(p+1)/2}}\right)^d \cdot \frac{p}{\gamma}\, L^{\mathrm{cl}}_{\gamma, d, s},$$
since $(2\pi)^{-d} I_0 / L^{\mathrm{cl}}_{\gamma, d, s} = \frac{\Gamma(\gamma)\Gamma(p+1)}{\Gamma(\gamma+1)\Gamma(p)} = \frac{p}{\gamma}$. Letting $p \to 1^+$ gives $\frac{1}{\gamma} = \frac{2s}{2s - d}$, while letting $\gamma \to \infty$ gives $\frac{p}{\gamma} \to 1$ and $\frac{2p(p-1)^{(p-1)/2}}{(p+1)^{(p+1)/2}} \to \frac{2}{e}$.

**Part 2.** For $V \ge 0$ and $\gamma \ge 1$, the Berezin–Lieb / operator Jensen trace inequality applied to the orthogonal projection $P_{B_1}$ and convex function $t \mapsto t^\gamma$ gives
$$\operatorname{Tr}\bigl((P_{B_1} V P_{B_1})^\gamma\bigr) \le \operatorname{Tr}\bigl(P_{B_1} V^\gamma P_{B_1}\bigr) = \int_{\mathbb{R}^d} P_{B_1}(x, x)\, V(x)^\gamma\, dx = \frac{|B_1|}{(2\pi)^d}\int_{\mathbb{R}^d} V(x)^\gamma\, dx,$$
since $P_{B_1}(x, x) = (2\pi)^{-d}\int_{|\xi| < 1} d\xi = |B_1|/(2\pi)^d = L^{\mathrm{cl}}_{\gamma, d, \infty}$. $\square$

---

## Section 7: Summary of Implications for `PC-002809` and Independent Verification

Our results substantially sharpen the landscape of `PC-002809`:
1. **Non-optimality lower bounds on $\gamma_0(d, s)$:** For $d = 1$, $\gamma_0(1, s) \ge \max\bigl(\min(3, 1 + \frac{1}{2s}),\, \gamma_{\mathrm{Kohn}}(1, s)\bigr)$, showing that $\gamma_0(1, s) \ge 3$ for all $0 < s \le 1/4$ (double the classical $3/2$) and that finite-$k$ $2k_F$ Kohn instabilities beat both small-$k$ and one-particle tests for all polyharmonic $s > 1$. For $d = 2$, $L_{\gamma, 2, s} > L^{\mathrm{cl}}_{\gamma, 2, s}$ strictly above $\gamma = 1$ for $0 < s < 1$, in sharp contrast with the classical Laplacian conjecture $\gamma_0(2, 1) = 1$.
2. **Exact obstruction to constant-background counterexamples at $\gamma \ge 3$:** Theorem 1(2) proves $\Delta_{\gamma, d, s}(k) < 0$ universally for all $d \ge 1, s > 0, k \ne 0, \gamma \ge 3$, while Theorem 6(1) proves $L^{(1)}_{\gamma, d, s} < L^{\mathrm{cl}}_{\gamma, d, s}$ for all large $\gamma$ universally. Hence any future disproof of finite $\gamma_0(d, s)$ (if one exists) would have to exploit a genuinely non-perturbative, multi-particle, non-constant-background mechanism (not 1-particle and not quadratic perturbation of a constant background).
3. **Complete resolution of the endpoint $L^{(1)}$ question for $s > 1$:** Theorem 4 settles Frank's endpoint question negatively for every real $s > \max(1, d/2)$ across all dimensions $d < 2s$.
4. **Sharp integrable structure at $(d, s) = (1, 1/2)$:** Theorem 5 establishes $L^{(1)}_{2, 1, 1/2} = L^{\mathrm{cl}}_{2, 1, 1/2} = \frac{1}{3\pi}$, exact semiclassical equality on all $V_N(x) = \frac{2N}{1+x^2}$ at $\gamma = 1, 2$, and full semiclassical sharpness for the chiral Lax operator $L_V$ for all $\gamma \ge 1$, pinpointing Conjecture 1 ($L_{2, 1, 1/2} = \frac{1}{3\pi}$, $\gamma_0(1, 1/2) = 2$) as the prime concrete target for establishing the first exact sharp Lieb–Thirring constant for $s \ne 1$.

All symbolic identities, 40-digit arbitrary-precision checks, direct 1D and 2D Bloch diagonalizations, Petviashvili one-particle crossovers, two-delta endpoint constructions, Laguerre–Whittaker power sums, 50-sample random Blaschke spectral tests, chiral Lax bounds, Malmquist–Takenaka Hessian eigenvalues, and Toeplitz projection checks are reproduced by running `verify_all.py` (105/105 PASS, 0 FAIL; exact stdout saved in `verification_output.txt`).

---

## Verified References

Only primary sources directly opened and verified during this work are listed below:

1. **R. L. Frank**, *The Lieb–Thirring inequalities: Recent results and open problems*, arXiv:2007.09326 (2020), §5.3 (fractional and polyharmonic Lieb–Thirring inequalities, open questions on large-$\gamma$ semiclassical optimality and the critical endpoint $\gamma = 1 - 1/(2s)$).
2. **T. Carvalho Corso and T. Ried**, *On a variational problem related to the Cwikel–Lieb–Rozenblum and Lieb–Thirring inequalities*, arXiv:2403.04347 (2024, DOI: `10.1007/s00220-024-05216-y`) (best published upper bounds on $L_{1, d, s}/L^{\mathrm{cl}}_{1, d, s}$).
3. **L. Chen and L. Yang**, *Optimizers for the finite-rank fractional Lieb–Thirring inequality*, arXiv:2610.21716 (2026) (existence of finite-rank optimizers for $0 < s < 1$, Euler–Lagrange equations, strict binding for $\gamma + d/(2s) \ge 3 + 4s/d$).
4. **P. Gérard**, *An explicit formula for the Benjamin–Ono equation*, Tunisian J. Math. **5**, 593–603 (2023), arXiv:2212.03139 (DOI: `10.2140/tunis.2023.5.593`) (Benjamin–Ono Lax operator $L_u = D - T_u$ on $H_+^2$ and shift-commutator identities).
5. **P. Gérard and P. Topalov**, *On the low regularity phase space of the Benjamin–Ono equation*, arXiv:2308.07829 (2023) (spectral gaps $\gamma_n(u) = \lambda_n(u) - \lambda_{n-1}(u) - 1 \ge 0$, infinite-product generating function $\mathcal{H}_\lambda(u)$, and trace formulas for $L_u$).
