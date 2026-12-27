# Global Optimality of Biased Stripe Domains in Finite-Thickness Ferroelectric Films Throughout a Uniform Interval of Small Polarization Bias

**Problem:** Physics Commons **PC-91143** (Issue `#10108`)  
**Answer:** **YES.** There exists an absolute constant $m_\star \in (0, 1/2)$ such that for every $J > 0$, every $L > 0$, every $m \in [-m_\star, m_\star]$, and every $u \in BV(T_L^2; \{-1, 1\})$ of mean $m$,
$$\mathcal{E}_J(u) \ge S_J(m),$$
with equality if and only if $u$ is an optimal biased straight stripe of period $P_J(m)$ compatible with $T_L^2$.

---

## Main Theorem and Proof Overview

Let $T_L^2 = (\mathbb{R}/L\mathbb{Z})^2$ for $L > 0$, and for $m \in (-1, 1)$ let
$$\mathcal{A}^m(T_L^2) := \left\{ u \in BV(T_L^2; \{-1, 1\}) : \fint_{T_L^2} u(x)\,dx = m \right\}.$$
With $\widehat{u}_k := L^{-2} \int_{T_L^2} u(x) e^{-i k \cdot x}\,dx$ ($k \in (2\pi/L)\mathbb{Z}^2$) and $F(r) := (1 - e^{-r})/r$ ($F(0) = 1$), the finite-thickness ferroelectric film energy density is
$$\mathcal{E}_J(u) = \frac{J}{L^2} |Du|(T_L^2) + \sum_{k \in (2\pi/L)\mathbb{Z}^2} F(|k|) |\widehat{u}_k|^2, \qquad J > 0,$$
where $|Du|(T_L^2) = 2 P(E; T_L^2)$ for $E := \{u = 1\}$. For $f = (1+m)/2 \in (0, 1)$, the optimized straight-stripe energy density is
$$S_J(m) := \inf_{P > 0} S_J(m, P), \qquad S_J(m, P) := \frac{4J}{P} + m^2 + \frac{4P}{\pi^3} \sum_{n=1}^\infty \frac{\sin^2(\pi n f)}{n^3} \left(1 - e^{-2\pi n/P}\right).$$

**Main Theorem (Affirmative Resolution of PC-91143).** *There exists an absolute constant $m_\star \in (0, 1/2)$ such that for every $J > 0$, every $L > 0$, every $m \in [-m_\star, m_\star]$, and every $u \in \mathcal{A}^m(T_L^2)$,*
$$\mathcal{E}_J(u) \ge S_J(m).$$
*Moreover, letting $P_J(m) > 0$ be the unique minimizer of $P \mapsto S_J(m, P)$, equality holds if and only if $u(x) = s_{m, P_J(m)}(x \cdot e + \tau)$ for some $\tau \in \mathbb{R}$ and $e = P_J(m) a / L$ with $a \in \mathbb{Z}^2 \setminus \{0\}$ and $|a| = L / P_J(m)$, where $s_{m, P}$ is the $P$-periodic binary profile with alternating layers of widths $f P$ (value $+1$) and $(1-f) P$ (value $-1$).*

### Proof Architecture

The proof proceeds in four self-contained stages:

1. **Positive resolvent superposition and period alignment (Section 1).** Using the positive decomposition $F(|k|) = \int_0^\infty (|k|^2 + \lambda^2)^{-1}\,d\mu(\lambda)$ with $d\mu(\lambda) = \frac{2}{\pi}(1 - \cos\lambda)\,d\lambda$ and the period-aligned wall-cost allocation $J_\lambda(P) = \lambda^{-3} J_1(\lambda P)$ (with $\int_0^\infty J_\lambda(P_J(m))\,d\mu(\lambda) = J$), rescaling $x \mapsto \lambda x$ reduces the Main Theorem to a single screened Yukawa theorem (**Theorem Y**): proving the existence of an absolute constant $m_\star \in (0, 1/2)$ such that for **every** $P \in (0, \infty)$, **every** $L > 0$, **every** $|m| \le m_\star$, and **every** $u \in \mathcal{A}^m(T_L^2)$,
   $$E_{1, J_1(P)}^m(u) := \frac{J_1(P)}{L^2} |Du|(T_L^2) + N_1(u) \ge S_{1, J_1(P)}(m),$$
   where $N_\lambda(u) := L^{-2}\langle u, (-\Delta + \lambda^2)^{-1} u\rangle$.

2. **Exact two-phase calibration identity for biased screened Yukawa (Section 2).** Extending Reggiani's unscreened calibration (`arXiv:2612.39434v1`) to arbitrary screening scale $P > 0$ and arbitrary bias $m \in (-1, 1)$, we shift the potential to $w = v - c$ (where $c$ is the exact wall value of $v$ on the biased 1D stripe) so that the conserved 1D first integral $|b|^2 - w^2 + 2(u-c)w = A^2$ matches on both phases. We construct **distinct** phase-adapted radial calibration fields $z_\pm(b) = \beta_\pm(|b|)\, b/|b|$ on $E$ and $E^c$ whose sum satisfies the exact normalization $\beta_+(r) + \beta_-(r) \le \beta_+(A) + \beta_-(A) = 2$ via $I_+ + I_- = J_1(P)$. Integrating by parts on each phase yields the exact identity (for every $C^2$ interface $\Gamma = \partial E$)
   $$L^2 \Bigl(E_{1, J_1(P)}^m(u) - S_{1, J_1(P)}(m)\Bigr) = \mathcal{I}(u) + \mathcal{H}(u) + \mathcal{W}(u) + \mathcal{F}(u),$$
   where $\mathcal{I}, \mathcal{H}, \mathcal{W} \ge 0$ vanish simultaneously if and only if $u$ is an optimal biased stripe, and the sole signed remainder is the boundary flux
   $$\mathcal{F}(u) = \int_\Gamma \bigl(f_+(|b|) - f_-(|b|)\bigr)\, Y \cdot \nu_E \, d\mathcal{H}^1,$$
   with the exact closed-form weight $f_\sigma(r) = \frac{1}{2} - \frac{\delta_\sigma^2}{2 r^2}(\operatorname{arsinh}(r/\delta_\sigma))^2$ for $r \le A$. Crucially, in the deep-screened regime $P \to \infty$ (with minority layer width $b = (1-f)P \gg 1$), the asymmetry $f_+(A) - f_-(A) = \frac{b^2}{8\sinh^2(b/2)} - \frac{a^2}{8\sinh^2(a/2)}$ decays **exponentially** as $O(b^2 e^{-b})$.

3. **Uniform regularity of global minimizers across all $P \in (0, \infty)$ (Section 3).** We partition $P \in (0, \infty)$ into weak screening ($P \in (0, \mu_0]$, rescaled by $P$ to unit period with screening parameter $\mu = P$), moderate screening ($P \in [\mu_0, P_1]$), and deep screening ($P \in [P_1, \infty)$).
   - For weak screening $\mu \in (0, \mu_0]$, we give a **completely self-contained** 2D proof of uniform local energy distribution, $L^\infty$ bounds on $(\tilde w_0, \tilde b)$, uniform $(\Lambda, r_0)$-minimality, $C^{3,\alpha}$ curvature bounds, two-sided reach, and inradius — independent of $\mu \in (0, \mu_0]$ and torus size $\Lambda \ge \Lambda_*$ — by constructing a boundary-layer competitor via the 2D screened Neumann Green function (method of images) and unit-square quantization, yielding the backward-decaying differential inequality $F(\ell) \le C_1 \ell^2 + C_3 (F'(\ell))^{4/3}$.
   - For moderate and deep screening $P \in [\mu_0, \infty)$, the maximum principle immediately gives $\|v\|_{L^\infty} \le 1$ and $\|b\|_{L^\infty} \le C_0$, while the exact global flux identity $\int_{\partial^* E} b \cdot \nu_E \,ds = \frac{1}{2}(L^2 - N_1(u)) \ge J_1(P) P(E; T_L^2)$ together with the elementary 2-torus isoperimetric inequality $P(E; T_L^2) \ge L/2$ yields uniform $(\Lambda, r_0)$-minimality, $C^{3,\alpha}$ regularity, $\|Db\|_{L^\infty} \le K$, and two-sided reach $\rho > 0$ with constants completely independent of $P \in [P_0, \infty)$ and $L \ge L_*(P)$.

4. **Modified 2D curvature cancellation with thick-ball cutoff and absorption (Sections 4–5).** For screened interactions, global minimizers do not satisfy an $O(1)$ inradius bound as $P \to \infty$ (stripe widths grow like $P$). We generalize Reggiani's slab-collapsing curvature lemma in $d = 2$ by dropping the global inradius hypothesis and instead augmenting the high-curvature bad set $\mathcal{P}$ with a maximal $2R$-separated net $\mathcal{Q} \subset \{x \in E^c : \operatorname{dist}(x, \Gamma) \ge R\}$. By Gauss–Bonnet in $d = 2$, $\int_{\Gamma_t} H_t\,ds$ is invariant during the slab collapse, yielding the explicit $R$-dependent estimate
   $$\left|\int_\Gamma H\,ds\right| \le C(\rho, M)\Bigl(R^4 \mathcal{K} + R^2 |\mathcal{Q}|^{1/2} \mathcal{K}^{1/2} + R |\mathcal{Q}|\Bigr).$$
   On each disjoint ball $B_{R/2}(\bar z_j) \subset E^c$ ($\bar z_j \in \mathcal{Q}$), the comparison principle forces $|\eta_-| \ge \frac{1}{2} e^{-b/2}$, so $|\mathcal{Q}| \le C R^{-2} e^{b} \mathcal{W}_-(u)$. Choosing $R = e^{b/5}$ in the deep-screened regime yields
   $$\bigl(f_+(A) - f_-(A)\bigr) \left|\int_\Gamma H\,ds\right| \le C b^2 e^{-b/5} \mathcal{D}(u) \longrightarrow 0 \quad (P \to \infty),$$
   proving **Theorem Y** for **all** $|m| \le 1/2$ once $P \ge P_1$. In the remaining regimes $P \in (0, \mu_0]$ and $P \in [\mu_0, P_1]$, the absorption estimate gives $|\mathcal{F}(u)| \le C |m| \mathcal{D}(u)$, closing the proof for $|m| \le m_\star$.

---

## Section 1: Resolvent Superposition and Reduction to Uniform Screened Yukawa

### 1.1 Positive Resolvent Decomposition

For every $r > 0$, Fourier cosine inversion of $e^{-r|z|}/(2r)$ (or contour integration) gives
$$F(r) = \frac{1 - e^{-r}}{r} = \int_0^\infty \frac{d\mu(\lambda)}{r^2 + \lambda^2}, \qquad d\mu(\lambda) := \frac{2}{\pi}(1 - \cos\lambda)\,d\lambda \ge 0.$$
By monotone convergence as $r \downarrow 0$, $\int_0^\infty \lambda^{-2}\,d\mu(\lambda) = 1 = F(0)$. Let $R_\lambda := (-\Delta + \lambda^2)^{-1}$ on $T_L^2$, and set
$$N_\lambda(u) := \frac{1}{L^2} \int_{T_L^2} u(x) (R_\lambda u)(x)\,dx = \sum_{k \in (2\pi/L)\mathbb{Z}^2} \frac{|\widehat{u}_k|^2}{|k|^2 + \lambda^2}.$$
By Parseval's identity and Tonelli's theorem, for every $u \in \mathcal{A}^m(T_L^2)$,
$$\sum_{k \in (2\pi/L)\mathbb{Z}^2} F(|k|) |\widehat{u}_k|^2 = \int_0^\infty N_\lambda(u)\,d\mu(\lambda). \tag{1.1}$$

### 1.2 Exact 1D Biased Screened Stripe Quantities

Fix $m \in (-1, 1)$, $f = (1+m)/2$, and period $P > 0$. Set $a := f P$ and $b := (1-f) P$ (layer widths of the $+1$ and $-1$ phases). By color-reversal symmetry $u \mapsto -u$ (which preserves $\mathcal{E}_J$, $N_\lambda$, and $S_J$ while sending $m \mapsto -m$), we may assume without loss of generality that $m \in [0, 1)$, so $a \ge b > 0$.

For $\lambda > 0$, define
$$A_0(\lambda P) := \tanh\!\left(\frac{\lambda a}{2}\right), \qquad B_0(\lambda P) := \tanh\!\left(\frac{\lambda b}{2}\right), \qquad T_\lambda(P) := \frac{A_0(\lambda P) B_0(\lambda P)}{A_0(\lambda P) + B_0(\lambda P)}.$$
Consider first $\lambda = 1$ (dropping the argument $P$ when unambiguous: $A_0 = \tanh(a/2)$, $B_0 = \tanh(b/2)$, $T = T_1(P)$). Define
$$A := 2 T = \frac{2 A_0 B_0}{A_0 + B_0}, \qquad c := \frac{A_0 - B_0}{A_0 + B_0} \in [0, 1). \tag{1.2}$$
Notice immediately that
$$1 - c = \frac{2 B_0}{A_0 + B_0}, \qquad 1 + c = \frac{2 A_0}{A_0 + B_0}, \qquad \frac{A}{1 - c} = A_0 = \tanh\!\left(\frac{a}{2}\right) < 1, \qquad \frac{A}{1 + c} = B_0 = \tanh\!\left(\frac{b}{2}\right) < 1. \tag{1.3}$$
Let $u_{\mathrm{str}}(x)$ be the 1D $P$-periodic profile equal to $+1$ on $(-a/2, a/2)$ and $-1$ on $(a/2, a/2 + b)$. The periodic solution $v_{\mathrm{str}}$ of $-v_{\mathrm{str}}'' + v_{\mathrm{str}} = u_{\mathrm{str}}$ is
$$v_{\mathrm{str}}(x) = \begin{cases} 1 + (c - 1)\dfrac{\cosh x}{\cosh(a/2)}, & x \in [-a/2, a/2], \\[2mm] -1 + (c + 1)\dfrac{\cosh(x - a/2 - b/2)}{\cosh(b/2)}, & x \in [a/2, a/2 + b]. \end{cases}$$
Direct differentiation shows that $v_{\mathrm{str}}$ and $B_{\mathrm{str}} := -v_{\mathrm{str}}'$ are continuous across every wall, with
$$v_{\mathrm{str}}(\pm a/2) = c, \qquad B_{\mathrm{str}}(a/2) = (1 - c)\tanh(a/2) = A, \qquad B_{\mathrm{str}}(-a/2) = -A.$$
Setting $w_{\mathrm{str}} := v_{\mathrm{str}} - c$ and $\tilde{u}_{\mathrm{str}} := u_{\mathrm{str}} - c$, we have $-w_{\mathrm{str}}'' + w_{\mathrm{str}} = \tilde{u}_{\mathrm{str}}$ and $w_{\mathrm{str}} = 0$ at every wall. On each phase, $\tilde{u}_{\mathrm{str}}$ is constant ($\tilde{u}_{\mathrm{str}} = 1-c$ on $+1$, $\tilde{u}_{\mathrm{str}} = -(1+c)$ on $-1$), so
$$\frac{d}{dx}\Bigl(B_{\mathrm{str}}^2 - w_{\mathrm{str}}^2 + 2 \tilde{u}_{\mathrm{str}} w_{\mathrm{str}}\Bigr) = 2 B_{\mathrm{str}}(\tilde{u}_{\mathrm{str}} - w_{\mathrm{str}}) + 2 w_{\mathrm{str}} B_{\mathrm{str}} - 2 \tilde{u}_{\mathrm{str}} B_{\mathrm{str}} = 0.$$
Since $w_{\mathrm{str}} = 0$ and $|B_{\mathrm{str}}| = A$ at every wall, **both** phases obey the same first integral:
$$B_{\mathrm{str}}^2 - w_{\mathrm{str}}^2 + 2 \tilde{u}_{\mathrm{str}} w_{\mathrm{str}} \equiv A^2. \tag{1.4}$$
Consequently, setting $\delta_+ := (1-c)\operatorname{sech}(a/2)$ and $\delta_- := (1+c)\operatorname{sech}(b/2)$ (and $w_+ := a, w_- := b$), on phase $\sigma \in \{+1, -1\}$ we have
$$\mathcal{C}_\sigma(r) := \sqrt{(1 - \sigma c)^2 - (A^2 - r^2)_+} = \begin{cases} \sqrt{\delta_\sigma^2 + r^2}, & 0 \le r \le A, \\ 1 - \sigma c, & r > A, \end{cases}$$
and along the optimal stripe $\sigma B_{\mathrm{str}}' = \sigma(\tilde{u}_{\mathrm{str}} - w_{\mathrm{str}}) = \mathcal{C}_\sigma(|B_{\mathrm{str}}|)$, with $A / \delta_\sigma = \sinh(w_\sigma / 2)$ and $\int_0^A \mathcal{C}_\sigma(r)^{-1}\,dr = \operatorname{arsinh}(A/\delta_\sigma) = w_\sigma / 2$.

Define the phase integrals $I_\sigma$ ($\sigma \in \{+1, -1\}$) and the period-aligned wall tension $J_1(P)$:
$$I_\sigma := \int_0^A \frac{r^2}{\mathcal{C}_\sigma(r)}\,dr = \frac{1}{2}\left((1 - \sigma c) A - \frac{\delta_\sigma^2 w_\sigma}{2}\right), \qquad J_1(P) := 2\bigl(T_1(P) - P T_1'(P)\bigr). \tag{1.5}$$

**Lemma 1.1 (Exact biased Yukawa stripe identities).** *For every $P > 0$ and $m \in (-1, 1)$,*
$$J_1(P) = I_+ + I_- \tag{1.6}$$
*and the energy density of the optimal biased stripe for $E_{1, J_1(P)}^m(u) := J_1(P) L^{-2} |Du|(T_L^2) + N_1(u)$ is*
$$S_{1, J_1(P)}(m) := \frac{4 J_1(P)}{P} + 1 - \frac{8 T_1(P)}{P} = A^2 + 2 c m - c^2. \tag{1.7}$$

*Proof.* Using $A = 2 T_1(P)$, $1 - c = 2 B_0 / (A_0 + B_0)$, $1 + c = 2 A_0 / (A_0 + B_0)$, $a = fP$, and $b = (1-f)P$,
$$\begin{aligned}
I_+ + I_- &= \frac{1}{2}\Bigl[(1-c)A + (1+c)A - \frac{\delta_+^2 a}{2} - \frac{\delta_-^2 b}{2}\Bigr] \\
&= 2 T_1(P) - P\,\frac{B_0^2 f \operatorname{sech}^2(a/2) + A_0^2 (1-f)\operatorname{sech}^2(b/2)}{(A_0 + B_0)^2} = 2\bigl(T_1(P) - P T_1'(P)\bigr) = J_1(P),
\end{aligned}$$
proving (1.6). For (1.7), direct integration of $u_{\mathrm{str}} v_{\mathrm{str}}$ gives $N_1(u_{\mathrm{str}}) = 1 - 8 T_1(P)/P$. On the other hand, since $\fint_0^P w_{\mathrm{str}} = \fint_0^P (u_{\mathrm{str}} - c) = m - c$,
$$N_1(u_{\mathrm{str}}) = \fint_0^P (B_{\mathrm{str}}^2 + v_{\mathrm{str}}^2)\,dx = \fint_0^P (B_{\mathrm{str}}^2 + w_{\mathrm{str}}^2)\,dx + 2 c m - c^2.$$
Integrating $(B_{\mathrm{str}} w_{\mathrm{str}})' = (\tilde{u}_{\mathrm{str}} - w_{\mathrm{str}})w_{\mathrm{str}} - B_{\mathrm{str}}^2$ over one period gives $\int_0^P \tilde{u}_{\mathrm{str}} w_{\mathrm{str}} = \int_0^P (B_{\mathrm{str}}^2 + w_{\mathrm{str}}^2)$, while integrating (1.4) gives $\int_0^P (B_{\mathrm{str}}^2 - w_{\mathrm{str}}^2 + 2 \tilde{u}_{\mathrm{str}} w_{\mathrm{str}}) = A^2 P$. Combining the two yields
$$\int_0^P (B_{\mathrm{str}}^2 + w_{\mathrm{str}}^2)\,dx = A^2 P - 2\int_0^P B_{\mathrm{str}}^2\,dx.$$
By the change of variables $r = |B_{\mathrm{str}}(x)|$ on each half-layer, $\int_0^P B_{\mathrm{str}}^2\,dx = 2(I_+ + I_-) = 2 J_1(P)$. Dividing by $P$ and adding $4 J_1(P)/P$ yields (1.7). $\square$

### 1.3 Period Alignment and Reduction to Theorem Y

For general $\lambda > 0$, define $J_\lambda(P) := \lambda^{-3} J_1(\lambda P) = \frac{2}{\lambda^3}(T_\lambda(P) - P T_\lambda'(P))$. As proved in the problem note (`proof.md`, §6) and verified directly from the strict concavity of $P \mapsto T_\lambda(P)$:
- For each fixed $\lambda > 0$ and $m \in (-1, 1)$, $P \mapsto J_\lambda(P)$ increases strictly from $0$ to $\lambda^{-3}$, and $S_{\lambda, J_\lambda(P)}(m) = \lambda^{-2} S_{1, J_1(\lambda P)}(m)$ is the unique optimal 1D stripe energy density for $E_{\lambda, J_\lambda(P)}^m(u) := J_\lambda(P) L^{-2} |Du| + N_\lambda(u)$.
- Since $J_\lambda(P) = O(P^3)$ as $\lambda \to 0$ and $0 < J_\lambda(P) \le \lambda^{-3}$ as $\lambda \to \infty$, the map $P \mapsto \int_0^\infty J_\lambda(P)\,d\mu(\lambda)$ is continuous and strictly increasing from $0$ to $\infty$, with $\partial_P S_J(m, P) = \frac{4}{P^2}\bigl[\int_0^\infty J_\lambda(P)\,d\mu(\lambda) - J\bigr]$.
- Hence for every $J > 0$ and $m \in (-1, 1)$, there is a unique optimal film stripe period $P = P_J(m) > 0$ satisfying
  $$J = \int_0^\infty J_\lambda(P_J(m))\,d\mu(\lambda), \qquad S_J(m) = \int_0^\infty S_{\lambda, J_\lambda(P_J(m))}(m)\,d\mu(\lambda). \tag{1.8}$$

For any $\lambda > 0$ and $u \in \mathcal{A}^m(T_L^2)$, setting $\tilde{u}(y) := u(y/\lambda)$ on $T_{\lambda L}^2$ gives $\tilde{u} \in \mathcal{A}^m(T_{\lambda L}^2)$ and
$$E_{\lambda, J_\lambda(P)}^m(u; T_L^2) = \lambda^{-2} E_{1, J_1(\lambda P)}^m(\tilde{u}; T_{\lambda L}^2), \qquad S_{\lambda, J_\lambda(P)}(m) = \lambda^{-2} S_{1, J_1(\lambda P)}(m).$$
Therefore, integrating over $\lambda \in (0, \infty)$ against $d\mu(\lambda) \ge 0$ reduces the Main Theorem completely to the following uniform single-Yukawa theorem:

**Theorem Y (Uniform Small-Bias Yukawa Theorem in $d = 2$).** *There exists an absolute constant $m_\star \in (0, 1/2)$ such that for every $P > 0$, every $L > 0$, every $m \in [-m_\star, m_\star]$, and every $u \in \mathcal{A}^m(T_L^2)$,*
$$E_{1, J_1(P)}^m(u; T_L^2) \ge S_{1, J_1(P)}(m). \tag{1.9}$$
*Equality holds if and only if $u$ is an optimal biased stripe of period $P$ compatible with $T_L^2$.*

---

## Section 2: Exact Two-Phase Calibration Identity for Biased Screened Yukawa

Fix $P > 0$, $m \in [0, 1/2]$, and let $J := J_1(P)$, $A, c, \delta_\pm, I_\pm, \mathcal{C}_\pm$ be as in Section 1.2. For each $\sigma \in \{+1, -1\}$, define on $[0, \infty)$ the calibration profile $\beta_\sigma$, angular weight $\omega_\sigma$, and flux weight $f_\sigma$ by
$$\beta_\sigma(0) = 0, \qquad \beta_\sigma'(r) := \frac{2\bigl((1 - \sigma c) - \mathcal{C}_\sigma(r)\bigr)}{J} = \frac{2(A^2 - r^2)_+}{J\bigl((1 - \sigma c) + \mathcal{C}_\sigma(r)\bigr)}, \tag{2.1}$$
$$\omega_\sigma(r) := \frac{J}{r^3}\bigl(\beta_\sigma(r) - r \beta_\sigma'(r)\bigr) = \frac{2}{r^3} \int_0^{\min\{r, A\}} \frac{t^2}{\mathcal{C}_\sigma(t)}\,dt, \qquad f_\sigma(r) := \frac{1}{r^2} \int_0^r \frac{t^3 \omega_\sigma(t)}{\mathcal{C}_\sigma(t)}\,dt. \tag{2.2}$$

**Lemma 2.1 (Exact closed forms and universal properties of the two-phase coefficients).** *For every $P > 0$, $m \in [0, 1/2]$, and $\sigma \in \{+1, -1\}$, the following hold:*
1. *(Closed forms and normalization)* $\beta_\sigma \in C^1([0, \infty))$ is nondecreasing with $\beta_\sigma(r) = 2 I_\sigma / J$ for $r \ge A$, so the averaged profile $\bar{\beta}(r) := \frac{1}{2}(\beta_+(r) + \beta_-(r))$ satisfies $0 \le \bar{\beta}(r) \le \bar{\beta}(A) = 1$, and for all $r \in [0, A]$:
   $$\bar{\beta}(r) \ge \frac{r}{A}, \qquad 1 - \bar{\beta}(r) \ge \frac{1}{2}\left(1 - \frac{r}{A}\right)^2. \tag{2.3}$$
   Moreover, for $0 < r \le A$,
   $$\omega_\sigma(r) = \frac{r\sqrt{\delta_\sigma^2 + r^2} - \delta_\sigma^2 \operatorname{arsinh}(r/\delta_\sigma)}{r^3}, \qquad f_\sigma(r) = \frac{1}{2} - \frac{\delta_\sigma^2}{2 r^2}\bigl(\operatorname{arsinh}(r/\delta_\sigma)\bigr)^2, \tag{2.4}$$
   while for $r > A$, $\omega_\sigma(r) = 2 I_\sigma / r^3$ and $f_\sigma(r) = r^{-2}\bigl(A^2 f_\sigma(A) + \frac{2 I_\sigma}{1 - \sigma c}(r - A)\bigr)$. In particular,
   $$f_+(A) - f_-(A) = \frac{b^2}{8\sinh^2(b/2)} - \frac{a^2}{8\sinh^2(a/2)} \ge 0. \tag{2.5}$$
2. *(Regularity)* $\omega_\sigma$ is continuous on $[0, \infty)$, $f_\sigma \in C^1([0, \infty))$ with $(r^2 f_\sigma(r))' = r^3 \omega_\sigma(r)/\mathcal{C}_\sigma(r)$ everywhere, and $\beta_\sigma, \omega_\sigma, f_\sigma$ are analytic on $[0, A)$ (with $\beta_\sigma$ odd and $\omega_\sigma, f_\sigma$ even). Both $f_\sigma$ and $f_\sigma'(r)/r$ are locally Lipschitz on $[0, \infty)$ (piecewise smooth with continuous value across $r = A$).
3. *(Strict coercivity of the bulk quadratic form)* For every $r > 0$, $\omega_\sigma(r) > 0$, $f_\sigma(r) > 0$, and
   $$\Delta_\sigma(r) := \frac{\omega_\sigma(r) r^2}{\mathcal{C}_\sigma(r)} - f_\sigma(r) - \frac{1}{4}\left(\frac{\omega_\sigma(r) r^2}{\mathcal{C}_\sigma(r)}\right)^2 > 0. \tag{2.6}$$
4. *(Universal flux-difference bounds)*
   - For all $P > 0$, $m \in [0, 1/2]$, and $r \in [0, A]$:
     $$r \, \bigl|f_+(r) - f_-(r)\bigr| \le \delta_- = (1 + c)\operatorname{sech}(b/2) \le 4 e^{-b/2}. \tag{2.7}$$
   - For every fixed $P_1 > 0$ and $K > 0$, in rescaled variables ($\mu = P \in (0, P_1]$, $\tilde{A} = A/\mu$, $\tilde{f}_\sigma(r) := \mu^{-2} f_\sigma(\mu r)$, $\tilde{g} := \tilde{f}_+ - \tilde{f}_-$):
     $$\|\tilde{g}\|_{W^{1,\infty}([0, 2\tilde{A}+K])} + \bigl\|\tilde{g}'(r)/r\bigr\|_{W^{1,\infty}([0, 2\tilde{A}+K])} \le C(P_1, K)\, |m|. \tag{2.8}$$
   - For $P \ge 10$, $m \in [0, 1/2]$ (so $b = \frac{1-m}{2}P \ge 2.5$), and any $K > 0$, setting $g(r) := f_+(r) - f_-(r)$:
     $$\|g\|_{W^{1,\infty}([A/4, 2A+K])} + \bigl\|g'(r)/r\bigr\|_{W^{1,\infty}([A/4, 2A+K])} \le C(K)\, b^2 e^{-b}. \tag{2.9}$$

*Proof.*
(1) Integrating by parts on $[0, A]$ using $\mathcal{C}_\sigma(A) = 1-\sigma c$ and $\mathcal{C}_\sigma'(r) = r/\mathcal{C}_\sigma(r)$ gives
$$J \beta_\sigma(A) = 2\int_0^A \bigl((1-\sigma c) - \mathcal{C}_\sigma(r)\bigr)\,dr = 2\int_0^A \frac{r^2}{\mathcal{C}_\sigma(r)}\,dr = 2 I_\sigma.$$
By Lemma 1.1, $\beta_+(A) + \beta_-(A) = 2(I_+ + I_-)/J = 2$, so $\bar{\beta}(A) = 1$. Since $\mathcal{C}_\pm$ are strictly increasing on $[0, A]$, $\bar{\beta}'$ is strictly decreasing on $[0, A]$, so $\bar{\beta}$ is strictly concave on $[0, A]$, giving $\bar{\beta}(r) \ge r/A$. Next, using $1 - \sigma c < 1 - \sigma c + \mathcal{C}_\sigma(t) \le 2(1 - \sigma c)$ on $[0, A]$, we obtain
$$J = \int_0^A \sum_{\sigma=\pm 1} \frac{A^2 - t^2}{1 - \sigma c + \mathcal{C}_\sigma(t)}\,dt \le \left(\frac{1}{1-c} + \frac{1}{1+c}\right)\int_0^A (A^2 - t^2)\,dt = \frac{4 A^3}{3(1 - c^2)},$$
while
$$J\bigl(1 - \bar{\beta}(r)\bigr) = \int_r^A \sum_{\sigma=\pm 1} \frac{A^2 - t^2}{1 - \sigma c + \mathcal{C}_\sigma(t)}\,dt \ge \frac{1}{1 - c^2}\int_r^A (A^2 - t^2)\,dt = \frac{A^3}{3(1-c^2)}\left(1 - \frac{r}{A}\right)^2\left(2 + \frac{r}{A}\right).$$
Dividing the two inequalities cancels $1 - c^2$ identically and yields $1 - \bar{\beta}(r) \ge \frac{1}{4}(1 - r/A)^2(2 + r/A) \ge \frac{1}{2}(1 - r/A)^2$.

For (2.4), integrating $2 t^2 / \sqrt{\delta_\sigma^2 + t^2} = (t\sqrt{\delta_\sigma^2 + t^2})' - \delta_\sigma^2/\sqrt{\delta_\sigma^2 + t^2}$ yields the formula for $\omega_\sigma(r)$. Substituting into $r^2 f_\sigma(r) = \int_0^r t^3 \omega_\sigma(t)/\mathcal{C}_\sigma(t)\,dt$ gives
$$r^2 f_\sigma(r) = \int_0^r \left(t - \frac{\delta_\sigma^2 \operatorname{arsinh}(t/\delta_\sigma)}{\sqrt{\delta_\sigma^2 + t^2}}\right)dt = \frac{r^2}{2} - \frac{\delta_\sigma^2}{2}\bigl(\operatorname{arsinh}(r/\delta_\sigma)\bigr)^2,$$
since $\frac{d}{dt}\bigl[\frac{1}{2}(\operatorname{arsinh}(t/\delta_\sigma))^2\bigr] = \operatorname{arsinh}(t/\delta_\sigma)/\sqrt{\delta_\sigma^2 + t^2}$. Evaluating at $r = A$ using $A/\delta_+ = \sinh(a/2)$ and $A/\delta_- = \sinh(b/2)$ gives (2.5), which is nonnegative since $x \mapsto x / \sinh x$ decreases on $(0, \infty)$ and $a \ge b$.

(2) Continuity of $\omega_\sigma$ and $f_\sigma$ across $r = A$ is immediate from (2.2). Since $r f_\sigma'(r) + 2 f_\sigma(r) = r^2 \omega_\sigma(r)/\mathcal{C}_\sigma(r)$ and the right-hand side is continuous at $r = A$ (equal to $2 I_\sigma / (A(1-\sigma c))$ from both sides), $f_\sigma'(r)$ is continuous across $r = A$ and piecewise smooth with bounded one-sided derivatives at $r = A$, so $f_\sigma$ and $f_\sigma'(r)/r$ are locally Lipschitz.

(3) On $(0, A]$, write $\omega_\sigma(r) r^2 / \mathcal{C}_\sigma(r) = 2\int_0^1 s^2 \frac{r}{\mathcal{C}_\sigma(rs)}\frac{r}{\mathcal{C}_\sigma(r)}\,ds$. Each factor $r/\sqrt{\delta_\sigma^2 + r^2 s^2}$ is strictly increasing in $r$, so $r \mapsto \omega_\sigma(r) r^2/\mathcal{C}_\sigma(r)$ is strictly increasing on $(0, A]$, giving $f_\sigma(r) = r^{-2}\int_0^r t (\omega_\sigma(t) t^2/\mathcal{C}_\sigma(t))\,dt < \frac{1}{2}\omega_\sigma(r) r^2 / \mathcal{C}_\sigma(r)$. Moreover, since $t^2 < \mathcal{C}_\sigma(t)^2 \le \mathcal{C}_\sigma(r)^2$ for $0 \le t \le r$,
$$\frac{\omega_\sigma(r) r^2}{\mathcal{C}_\sigma(r)} = \frac{2}{r \mathcal{C}_\sigma(r)}\int_0^r \frac{t^2}{\mathcal{C}_\sigma(t)}\,dt < \frac{2}{r \mathcal{C}_\sigma(r)}\int_0^r \mathcal{C}_\sigma(t)\,dt \le 2.$$
Hence $\Delta_\sigma(r) > \frac{1}{4}\frac{\omega_\sigma(r) r^2}{\mathcal{C}_\sigma(r)}\bigl(2 - \frac{\omega_\sigma(r) r^2}{\mathcal{C}_\sigma(r)}\bigr) > 0$ for $r \in (0, A]$. For $r > A$, $\mathcal{C}_\sigma(r) = 1-\sigma c$, $\omega_\sigma(r) r^2 = 2 I_\sigma / r$, and $(r^2 f_\sigma)' = 2 I_\sigma/(1-\sigma c)$, whence
$$\frac{d}{dr}\bigl[r^2 \Delta_\sigma(r)\bigr] = \frac{d}{dr}\left[\frac{2 I_\sigma}{1-\sigma c} r - r^2 f_\sigma(r) - \frac{I_\sigma^2}{(1-\sigma c)^2}\right] = 0,$$
so $\Delta_\sigma(r) = (A^2/r^2)\Delta_\sigma(A) > 0$.

(4) For (2.7), since $a \ge b$ and $1 - c \le 1 + c$, we have $\delta_+ \le \delta_-$ and $u \mapsto u^{-2}(\operatorname{arsinh} u)^2$ decreases on $(0, \infty)$, so $0 \le f_+(r) - f_-(r) \le \frac{\delta_-^2}{2 r^2}(\operatorname{arsinh}(r/\delta_-))^2$. By AM–GM, $1 + t^2 \ge 2t$ for $t \ge 0$, so $\operatorname{arsinh}(u) = \int_0^u (1+t^2)^{-1/2}\,dt \le \int_0^u (2t)^{-1/2}\,dt = \sqrt{2u}$ for all $u > 0$. Hence $(\operatorname{arsinh} u)^2/u \le 2$, and multiplying by $r$ gives $r|f_+(r) - f_-(r)| \le \frac{\delta_-}{2} \cdot 2 = \delta_- \le 4 e^{-b/2}$.

For (2.8), write $\tilde{f}_\sigma(r) = (r^2/\delta_\sigma^2)\Phi(\mu^2 r^2/\delta_\sigma^2)$ on $[0, \tilde{A}]$, where $\Phi(s) := (2s)^{-1}(1 - (\operatorname{arsinh}\sqrt{s})^2/s)$ is $C^\infty$ on $[0, \infty)$ with $\Phi(0) = 1/6$. On $(m, \mu) \in [-1/2, 1/2] \times [0, P_1]$, $\delta_\sigma$ is smooth and uniformly bounded away from $0$, and satisfies the exchange symmetry $\delta_+(-m, \mu) = \delta_-(m, \mu)$; likewise $\tilde{I}_\sigma := \mu^{-3} I_\sigma$ is smooth and satisfies $\tilde{I}_+(-m, \mu) = \tilde{I}_-(m, \mu)$. Hence $\tilde{g} = \tilde{f}_+ - \tilde{f}_-$ vanishes identically at $m = 0$, and smooth dependence on $m$ yields (2.8) on $[0, \tilde{A}]$ and $[\tilde{A}, 2\tilde{A}+K]$, hence across $r = \tilde{A}$ by $C^1$ continuity.

For (2.9), when $P \ge 10$ and $m \in [0, 1/2]$ we have $b \ge 2.5$ and $A \in [1/2, 1]$. On $[A/4, A]$, $r \ge 1/8$, $\delta_\pm \le 4 e^{-b/2}$, $\operatorname{arsinh}(r/\delta_\pm) \le C b$, and $\frac{d}{dr}\operatorname{arsinh}(r/\delta_\pm) = (r^2 + \delta_\pm^2)^{-1/2} \le 8$, so direct differentiation of (2.4) bounds $|g|, |g'|, |g''|$ by $C b^2 e^{-b}$. On $[A, 2A+K]$, $r^2 g(r) = A^2 g(A) + \bigl(\frac{2 I_+}{1-c} - \frac{2 I_-}{1+c}\bigr)(r - A)$ where $\frac{2 I_+}{1-c} - \frac{2 I_-}{1+c} = \frac{\delta_-^2 b}{2(1+c)} - \frac{\delta_+^2 a}{2(1-c)} = O(b e^{-b})$ and $g(A) = O(b^2 e^{-b})$, proving (2.9). $\square$

### 2.1 The Exact Calibration Identity

Given $u \in \mathcal{A}^m(T_L^2)$ with $E := \{u = 1\}$ having $C^2$ boundary $\Gamma = \partial E$ and outer unit normal $\nu = \nu_E$, let $v = (-\Delta + 1)^{-1} u$, $w := v - c$, $\tilde{u} := u - c$, $b := -\nabla v = -\nabla w$, and $\hat{u} := \diver b = \tilde{u} - w$. By Li–Nirenberg elliptic transmission regularity (Reggiani `arXiv:2612.39434v1`, Lemma 4.2), $v \in C^{1, \gamma}(T_L^2)$ for all $\gamma < 1$, $v$ is smooth in the interior of each phase, $Db = -D^2 v$ has continuous one-sided traces on $\Gamma$, and on $\Gamma$:
$$[\hat{u}] = [u] = 2, \qquad [Db] = 2\,\nu \otimes \nu. \tag{2.10}$$
Set $n := b / |b|$ where $|b| > 0$, and define on $E$ ($\sigma = +1$) and $E^c$ ($\sigma = -1$):
$$z_\sigma := \beta_\sigma(|b|)\, n \quad (z_\sigma := 0\text{ if } b = 0), \qquad \eta_\sigma := w - \sigma\bigl((1 - \sigma c) - \mathcal{C}_\sigma(|b|)\bigr), \qquad Y := (\hat{u}\, I - Db)\, b.$$
At points with $|b| > 0$, decompose $Db$ in the orthonormal frame $(n, n^\perp)$ of $\mathbb{R}^2$ as
$$Db = \begin{pmatrix} s & \zeta \\ \zeta & \kappa \end{pmatrix}, \qquad \hat{u} = s + \kappa,$$
and define the nonnegative bulk defect density on phase $\sigma \in \{+1, -1\}$:
$$W_\sigma := \begin{cases} \eta_\sigma^2 + \dfrac{\omega_\sigma(|b|)\,|b|^2}{\mathcal{C}_\sigma(|b|)}\bigl(\zeta^2 + \kappa^2 + \eta_\sigma \kappa\bigr), & |b| > 0, \\[2mm] \eta_\sigma^2, & b = 0. \end{cases} \tag{2.11}$$
(Notice that in $d = 2$, the transverse block $M$ is the scalar $\kappa$, so $|M|^2 - \kappa^2 = 0$; completing the square gives
$$W_\sigma = \left(\eta_\sigma + \frac{\omega_\sigma(|b|)\,|b|^2}{2\mathcal{C}_\sigma(|b|)}\kappa\right)^2 + \frac{\omega_\sigma(|b|)\,|b|^2}{\mathcal{C}_\sigma(|b|)}\zeta^2 + \Bigl(\Delta_\sigma(|b|) + f_\sigma(|b|)\Bigr)\kappa^2 \ge 0, \tag{2.12}$$
where $\Delta_\sigma + f_\sigma > 0$ by Lemma 2.1(3).)

Define the four global quantities:
$$\mathcal{I}(u) := J \int_\Gamma \bigl(2 - (z_+ + z_-) \cdot \nu\bigr)\,d\mathcal{H}^1, \qquad \mathcal{H}(u) := \int_{T_L^2} (|b|^2 - A^2)_+\,dx,$$
$$\mathcal{W}(u) := \mathcal{W}_+(u) + \mathcal{W}_-(u) := \int_E W_+\,dx + \int_{T_L^2 \setminus E} W_-\,dx, \qquad \mathcal{F}(u) := \int_\Gamma \bigl(f_+(|b|) - f_-(|b|)\bigr)\, Y \cdot \nu \, d\mathcal{H}^1,$$
and let $\mathcal{D}(u) := \mathcal{I}(u) + \mathcal{H}(u) + \mathcal{W}(u) \ge 0$. Note that by (2.10), $[Y] = [\hat{u}] b - [Db] b = 2(b - (b \cdot \nu)\nu)$ is purely tangential on $\Gamma$, so $Y \cdot \nu$ has matching continuous traces from both sides of $\Gamma$ and $\mathcal{F}(u)$ is well defined.

**Proposition 2.2 (Exact biased Yukawa calibration identity).** *For every $P > 0$, $m \in [0, 1/2]$, $L > 0$, and every $u \in \mathcal{A}^m(T_L^2)$ whose interface $\Gamma = \partial E$ is of class $C^2$,*
$$L^2 \Bigl(E_{1, J_1(P)}^m(u) - S_{1, J_1(P)}(m)\Bigr) = \mathcal{I}(u) + \mathcal{H}(u) + \mathcal{W}(u) + \mathcal{F}(u). \tag{2.13}$$

*Proof.* Since $|z_+ + z_-| = \beta_+(|b|) + \beta_-(|b|) = 2\bar{\beta}(|b|) \le 2$ by Lemma 2.1(1), we have $\mathcal{I}(u) \ge 0$. Applying the divergence theorem separately on $E$ (outer normal $+\nu$) and $T_L^2 \setminus E$ (outer normal $-\nu$) gives
$$J |Du|(T_L^2) = 2 J \int_\Gamma d\mathcal{H}^1 = \mathcal{I}(u) + J\int_\Gamma (z_+ + z_-) \cdot \nu\,d\mathcal{H}^1 = \mathcal{I}(u) + J\int_E \diver z_+\,dx - J\int_{T_L^2 \setminus E} \diver z_-\,dx.$$
Since $\fint_{T_L^2} w = m - c$ and $v = w + c$, Lemma 1.1 gives
$$L^2\bigl(E_{1, J_1(P)}^m(u) - S_{1, J_1(P)}(m)\bigr) = \mathcal{I}(u) + \int_E \bigl(|b|^2 + w^2 + J \diver z_+ - A^2\bigr)\,dx + \int_{T_L^2 \setminus E} \bigl(|b|^2 + w^2 - J \diver z_- - A^2\bigr)\,dx.$$
Now fix an interior point of phase $\sigma \in \{+1, -1\}$ with $|b| > 0$. Using $\nabla|b| = Db\,n$ and $b \cdot Db\, b = \hat{u}|b|^2 - b \cdot Y$, we compute
$$\diver z_\sigma = \beta_\sigma'(|b|)\, n \cdot Db\, n + \frac{\beta_\sigma(|b|)}{|b|}(\hat{u} - n \cdot Db\, n) = \hat{u}\,\beta_\sigma'(|b|) + \frac{\omega_\sigma(|b|)}{J}\, b \cdot Y.$$
Using $\sigma \hat{u} = (1 - \sigma c) - \sigma w$:
- If $|b| \le A$, then $J \beta_\sigma'(|b|) = 2((1-\sigma c) - \mathcal{C}_\sigma(|b|))$ and $(1-\sigma c)^2 - \mathcal{C}_\sigma(|b|)^2 = A^2 - |b|^2$, so
  $$\begin{aligned}
  |b|^2 + w^2 + J \beta_\sigma'(|b|)\bigl((1-\sigma c) - \sigma w\bigr)
  &= |b|^2 + \bigl((1-\sigma c)^2 - \mathcal{C}_\sigma^2\bigr) + \bigl((1-\sigma c) - \mathcal{C}_\sigma\bigr)^2 - 2\bigl((1-\sigma c) - \mathcal{C}_\sigma\bigr)\sigma w + w^2 \\
  &= A^2 + \eta_\sigma^2.
  \end{aligned}$$
- If $|b| > A$, then $\beta_\sigma'(|b|) = 0$, $\mathcal{C}_\sigma(|b|) = 1-\sigma c$, and $\eta_\sigma = w$, giving $A^2 + (|b|^2 - A^2)_+ + \eta_\sigma^2$.

Hence in both cases,
$$|b|^2 + w^2 + J \sigma \diver z_\sigma = A^2 + (|b|^2 - A^2)_+ + \eta_\sigma^2 + \omega_\sigma(|b|)\,\sigma\, b \cdot Y. \tag{2.14}$$
Next, inside each phase $\tilde{u}$ is constant, so $\diver Y = \hat{u}^2 - |Db|^2 = 2(s\kappa - \zeta^2)$ (since $|Db|^2 = s^2 + 2\zeta^2 + \kappa^2$ and $\hat{u}^2 = (s+\kappa)^2$ in $d=2$), while $b \cdot Y = |b|^2 \kappa$ and $\nabla|b| \cdot Y = |b|(s\kappa - \zeta^2)$. Using $|b| f_\sigma'(|b|) + 2 f_\sigma(|b|) = \omega_\sigma(|b|)|b|^2/\mathcal{C}_\sigma(|b|)$ and $s\kappa = \hat{u}\kappa - \kappa^2$,
$$\diver\bigl(f_\sigma(|b|) Y\bigr) = \frac{\omega_\sigma(|b|)\,|b|^2}{\mathcal{C}_\sigma(|b|)}(\hat{u}\kappa - \kappa^2 - \zeta^2).$$
Since $\sigma \mathcal{C}_\sigma(|b|) - \hat{u} = \sigma \mathcal{C}_\sigma(|b|) - (\tilde{u} - w) = w - \sigma((1-\sigma c) - \mathcal{C}_\sigma(|b|)) = \eta_\sigma$, we have
$$\omega_\sigma(|b|)\,\sigma\, b \cdot Y = \frac{\omega_\sigma(|b|)\,|b|^2}{\mathcal{C}_\sigma(|b|)}(\hat{u} + \eta_\sigma)\kappa,$$
and subtracting gives
$$\eta_\sigma^2 + \omega_\sigma(|b|)\,\sigma\, b \cdot Y = W_\sigma + \diver\bigl(f_\sigma(|b|) Y\bigr). \tag{2.15}$$
By continuity (Lemma 2.1(2)), (2.14)–(2.15) extend to $\operatorname{int}\{b = 0\}$ and hence to the entire interior of each phase. Finally, since $f_\sigma(|b|) Y$ is continuous up to $\Gamma$ from each side with bounded divergence (by (2.15)), applying the divergence theorem on $\{x \in E : \operatorname{dist}(x, \Gamma) > s\}$ and $\{x \in E^c : \operatorname{dist}(x, \Gamma) > s\}$ and letting $s \downarrow 0$ yields
$$\int_E \diver\bigl(f_+(|b|) Y\bigr)\,dx + \int_{T_L^2 \setminus E} \diver\bigl(f_-(|b|) Y\bigr)\,dx = \int_\Gamma \bigl(f_+(|b|) - f_-(|b|)\bigr)\, Y \cdot \nu \, d\mathcal{H}^1 = \mathcal{F}(u),$$
which proves (2.13). $\square$

**Lemma 2.3 (Rigidity of vanishing nonnegative defects).** *Under the assumptions of Proposition 2.2, if $\mathcal{D}(u) = 0$, then $u(x) = s_{m, P}(x \cdot e + \tau)$ for some $\tau \in \mathbb{R}$ and $e = P a / L$ with $a \in \mathbb{Z}^2 \setminus \{0\}$ and $|a| = L/P$.*

*Proof.* Since $\mathcal{H}(u) = 0$ and $b$ is continuous, $|b| \le A$ everywhere. Since $\mathcal{I}(u) = 0$ and $\bar{\beta}(r) < 1$ on $[0, A)$, $b = A\nu$ on $\Gamma$. On $O := \{b \ne 0\}$, $\mathcal{W}(u) = 0$ and (2.12) imply $\zeta = \kappa = \eta_\sigma = 0$ a.e. in each phase, so $Db = \hat{u}\, n \otimes n$ and $Dn = |b|^{-1}(I - n \otimes n) Db = 0$ a.e. on $O$; thus $n$ is locally constant on $O$. Since $\Delta b = b$ in the interior of each phase, $b$ is real-analytic on $T_L^2 \setminus \Gamma$, and $|b| = A > 0$ on $\Gamma$ implies that $O$ is dense in each connected component of $T_L^2 \setminus \Gamma$. By analyticity, $n \otimes n$ extends to a constant rank-one matrix $e \otimes e$ ($e \in \mathbb{S}^1$) on $T_L^2$, so $b \parallel e$ everywhere and $\nu = \pm e$ on $\Gamma$. Thus $u(x) = g(x \cdot e)$ and $b(x) = B(x \cdot e) e$ are 1D, with $B$ strictly monotone from $-A$ to $+A$ across each $+1$ layer (slope $B' = \mathcal{C}_+(|B|)$) and from $+A$ to $-A$ across each $-1$ layer (slope $B' = -\mathcal{C}_-(|B|)$). Changing variables $t \mapsto B(t)$ gives exact widths $\int_{-A}^A \mathcal{C}_+(|B|)^{-1}\,dB = a = fP$ and $\int_{-A}^A \mathcal{C}_-(|B|)^{-1}\,dB = b = (1-f)P$. Periodicity on $T_L^2$ forces $a := L e / P \in \mathbb{Z}^2 \setminus \{0\}$. $\square$

---

## Section 3: Uniform Regularity of Global Minimizers Across All Screening Scales

By BV compactness on $T_L^2$, lower semicontinuity of $|Du|$, and continuity of $N_1$ in $L^2(T_L^2)$, a global minimizer $u \in \mathcal{A}^m(T_L^2)$ of $E_{1, J_1(P)}^m$ exists for every $P, L > 0$ and $m \in (-1, 1)$. We now establish uniform $C^{3,\alpha}$ regularity, reach, and field bounds across all $P \in (0, \infty)$ by splitting into weak screening ($P \in (0, \mu_0]$) and moderate/deep screening ($P \in [\mu_0, \infty)$).

### 3.1 Weak Screening ($P \in (0, \mu_0]$, Rescaled to Unit Period)

For $P \in (0, 1]$, rescale $y := x/P \in T_\Lambda^2$ with $\Lambda := L/P$ and $\mu := P \in (0, 1]$, and set $\tilde{u}(y) := u(Py)$, $\tilde{J}_\mu := J_1(\mu)/\mu^3$, $\tilde{v}(y) := \mu^{-2} v(\mu y)$, $\tilde{w}_0(y) := \tilde{v}(y) - m/\mu^2$ (the zero-mean potential), $\tilde{b}(y) := -\nabla_y \tilde{w}_0(y) = \mu^{-1} b(\mu y)$. Note that on $\mu \in (0, 1]$, $m \in [0, 1/2]$, $\tilde{J}_\mu$ is uniformly bounded above and below by absolute positive constants $c_* \le \tilde{J}_\mu \le C_*$ (as $\mu \to 0$, $\tilde{J}_\mu \to (1-m^2)/12 \in [1/16, 1/12]$). Subtracting the constant $m^2/\mu^2$ shows that $\tilde{u}$ globally minimizes
$$\mathcal{F}_\mu^m(\tilde{u}) := \tilde{J}_\mu |D\tilde{u}|(T_\Lambda^2) + \int_{T_\Lambda^2} \bigl(|\nabla \tilde{w}_0|^2 + \mu^2 \tilde{w}_0^2\bigr)\,dy, \qquad (-\Delta + \mu^2)\tilde{w}_0 = \tilde{u} - m,$$
which admits the dual flux formulation
$$\mathcal{F}_\mu^m(\tilde{u}) = \min_{\substack{b \in L^2, \, w \in L^2 \\ \diver b + \mu^2 w = \tilde{u} - m}} \left[ \tilde{J}_\mu |D\tilde{u}|(T_\Lambda^2) + \int_{T_\Lambda^2} \bigl(|b|^2 + \mu^2 w^2\bigr)\,dy \right], \tag{3.1}$$
attained uniquely at $(b, w) = (\tilde{b}, \tilde{w}_0)$ (since any admissible perturbation $(\delta b, \delta w)$ satisfies $\int (-\nabla \tilde{w}_0 \cdot \delta b + \mu^2 \tilde{w}_0 \delta w) = \int \tilde{w}_0 (\diver \delta b + \mu^2 \delta w) = 0$).

**Lemma 3.1 (2D Screened Neumann Green-function trace bound).** *Let $L_0 \ge 16$ and $Q_{L_0} := (0, L_0)^2$. For every $g \in L^2(\partial Q_{L_0})$, the unique weak solution $\hat{\psi} \in H^1(Q_{L_0})$ of $-\Delta \hat{\psi} + \hat{\psi} = 0$ in $Q_{L_0}$, $-\partial_\nu \hat{\psi} = g$ on $\partial Q_{L_0}$ satisfies*
$$\int_{Q_{L_0}} \bigl(|\nabla \hat{\psi}|^2 + \hat{\psi}^2\bigr)\,dx \le 8 \|g\|_{L^2(\partial Q_{L_0})}^2, \qquad \|\hat{\psi}\|_{L^\infty(Q_{L_0})} \le C_G \|g\|_{L^2(\partial Q_{L_0})}, \tag{3.2}$$
*where $C_G > 0$ is an absolute constant independent of $L_0 \ge 16$.*

*Proof.* On a boundary strip of width $1$ along each of the four sides of $Q_{L_0}$ ($L_0 \ge 16$), the 1D trace inequality $|h(0)|^2 \le 2\int_0^1 (h(t)^2 + h'(t)^2)\,dt$ integrated over the transverse direction gives $\int_{\partial Q_{L_0}} \hat{\psi}^2\,ds \le 8\int_{Q_{L_0}} (\hat{\psi}^2 + |\nabla \hat{\psi}|^2)\,dx$. Testing the PDE against $\hat{\psi}$ gives $\int_{Q_{L_0}} (|\nabla \hat{\psi}|^2 + \hat{\psi}^2) = -\int_{\partial Q_{L_0}} g \hat{\psi} \le \|g\|_{L^2(\partial Q_{L_0})} \|\hat{\psi}\|_{L^2(\partial Q_{L_0})}$, yielding the first inequality of (3.2).

For the $L^\infty$ bound, by the method of even reflections across the four sides of $Q_{L_0}$, the Neumann Green function of $-\Delta + 1$ on $Q_{L_0}$ is
$$K_{L_0}(x, y) = \sum_{n \in \mathbb{Z}^2} \sum_{\varepsilon_1, \varepsilon_2 \in \{\pm 1\}} \frac{1}{2\pi} K_0\Bigl(\bigl|x - (\varepsilon_1 y_1 + 2 n_1 L_0,\, \varepsilon_2 y_2 + 2 n_2 L_0)\bigr|\Bigr),$$
where $K_0$ is the modified Bessel function of the second kind. For every line $\ell \subset \mathbb{R}^2$ and every $p \in \mathbb{R}^2$, monotonicity of $K_0$ gives $\int_\ell K_0(|p - z|)^2\,ds(z) \le \int_{-\infty}^\infty K_0(|t|)^2\,dt = \pi^2/2$. Thus each of the $36$ nearest reflections ($|n|_\infty \le 1$) has $L^2(\partial Q_{L_0})$ norm bounded by $4 \cdot \frac{1}{2\pi}\sqrt{\pi^2/2} = \sqrt{2}$. For $|n|_\infty \ge 2$, every image point lies at distance at least $(2|n|_\infty - 2) L_0 \ge L_0 |n|_\infty \ge 16 |n|_\infty$ from $x \in \overline{Q_{L_0}}$, so $K_0(r) \le C e^{-r}$ yields an exponentially convergent tail in $L^2(\partial Q_{L_0})$ bounded uniformly for $L_0 \ge 16$. By Minkowski's inequality, $\sup_{x \in \overline{Q_{L_0}}} \|K_{L_0}(x, \cdot)\|_{L^2(\partial Q_{L_0})} \le C_G$, and Cauchy–Schwarz in $\hat{\psi}(x) = -\int_{\partial Q_{L_0}} K_{L_0}(x, y) g(y)\,ds(y)$ yields the second inequality of (3.2). $\square$

**Proposition 3.2 (Self-contained uniform regularity for weak screening, $\mu \in (0, \mu_0]$).** *There exist absolute constants $\mu_0 \in (0, 1]$, $\Lambda_* \ge 4$, $\rho > 0$, $R > 0$, and $K > 0$ such that for every $\mu \in (0, \mu_0]$, every $m \in [0, 1/2]$, every $\Lambda \ge \Lambda_*$, and every global minimizer $\tilde{u} \in \mathcal{A}^m(T_\Lambda^2)$ of $\mathcal{F}_\mu^m$, there is an additive constant $\nu_{\mathrm{EL}} \in \mathbb{R}$ for which $\tilde{v}_{\mathrm{EL}} := \tilde{w}_0 - \nu_{\mathrm{EL}}/4$ satisfies*
$$\tilde{J}_\mu H + 2 \tilde{v}_{\mathrm{EL}} = 0 \quad \text{on } \Gamma, \qquad \|\tilde{w}_0\|_{L^\infty} + \|\tilde{v}_{\mathrm{EL}}\|_{L^\infty} + \|\tilde{b}\|_{L^\infty} + \|D\tilde{b}\|_{L^\infty} \le K,$$
*the periodic lift of $\Gamma = \partial E$ is a $C^{3,\alpha}$ curve ($\forall \alpha < 1$) with two-sided reach at least $\rho$, $\|H\|_{L^\infty(\Gamma)} + \|\nabla^\Gamma H\|_{L^\infty(\Gamma)} \le K$, and no ball of radius greater than $R$ is contained in the periodic lift of $E$ (or of $E^c$).*

*Proof.* Throughout the proof, $C, c > 0$ denote absolute constants independent of $\mu \in (0, \mu_0]$, $m \in [0, 1/2]$, and $\Lambda \ge \Lambda_*$.

*Step 0: Global energy bound and mass-swap control of nearly pure cubes.* For $\Lambda \ge 2$, testing $\mathcal{F}_\mu^m$ against $N = \lfloor \Lambda \rfloor$ parallel biased stripes of period $P_{\mathrm{test}} = \Lambda/N \in [1, 2)$ and using $(|k|^2 + \mu^2)^{-1} \le |k|^{-2}$ ($k \ne 0$) gives
$$\mathcal{F}_\mu^m(\tilde{u}) \le \tilde{J}_\mu \frac{4}{P_{\mathrm{test}}} \Lambda^2 + \frac{(1-m^2)^2}{12} P_{\mathrm{test}}^2 \Lambda^2 \le C_0 \Lambda^2. \tag{3.3}$$
By the maximum principle applied to $(-\Delta + \mu^2)\tilde{w}_0 = \tilde{u} - m \in [-3/2, 3/2]$, we have $|\tilde{w}_0(x)| \le 2/\mu^2$ everywhere.

We claim that there exists an absolute constant $\mu_0 \in (0, 1]$ such that for all $\mu \in (0, \mu_0]$, every square $Q_\ell \subset T_\Lambda^2$ ($\ell \ge 1$) with $\bar{u} := \fint_{Q_\ell} \tilde{u} > 31/32$ satisfies $\mu^2 \fint_{Q_\ell} \tilde{w}_0 \le 1/4$ (and symmetrically, if $\bar{u} < -31/32$, then $\mu^2 \fint_{Q_\ell} \tilde{w}_0 \ge -1/4$). Indeed, suppose $\bar{u} > 31/32$ and $\fint_{Q_\ell} \tilde{w}_0 > 1/(4\mu^2)$. Then $|E^c \cap Q_\ell| < \frac{1}{64}\ell^2$. Tile $Q_\ell$ into $\lceil \ell \rceil^2$ congruent squares of side $s = \ell / \lceil \ell \rceil \in (1/2, 1]$. At most $1/32$ of these tiles have $|E \cap Q_s| < \frac{1}{2} s^2$. Since $\tilde{w}_0 \le 2/\mu^2$, the excluded tiles plus $E^c \cap Q_\ell$ contribute at most $\frac{1}{32}\cdot\frac{2}{\mu^2} + \frac{1}{64}\cdot\frac{2}{\mu^2} = \frac{3}{32\mu^2}$ to $\fint_{Q_\ell} \tilde{w}_0$, so there exists a tile $Q_s(x_0) \subset Q_\ell$ with $|E \cap Q_s(x_0)| \ge \frac{1}{2} s^2 \ge \frac{1}{8}$ and $\int_{E \cap Q_s(x_0)} \tilde{w}_0 \ge \frac{5}{32\mu^2} s^2 \ge \frac{5}{128\mu^2}$. By cyclic averaging over vertical strips (unions of at most two vertical sub-rectangles of $Q_s(x_0)$) of $E$-measure exactly $1/8$, there exists a union $S \subset Q_s(x_0)$ of at most two rectangles such that $A_+ := E \cap S$ has $|A_+| = 1/8$ and $\int_{A_+} \tilde{w}_0 \ge \frac{5}{1024\mu^2}$.

Meanwhile, tile $T_\Lambda^2$ into $\lfloor \Lambda \rfloor^2$ squares $Q_{s'}(y_\alpha)$ of side $s' = \Lambda/\lfloor \Lambda \rfloor \in [1, 2)$. By (3.3), $\int_{T_\Lambda^2} \tilde{w}_0^2 \le (C_0/\mu^2)\Lambda^2$, so by Markov's inequality at most $\frac{1}{16}\Lambda^2$ of the area belongs to tiles with $\int_{Q_{s'}(y_\alpha)} |\tilde{w}_0| > 4\sqrt{C_0}(s')^2 / \mu$. Since $|E^c| = \frac{1-m}{2}\Lambda^2 \ge \frac{1}{4}\Lambda^2$, at least $\frac{1}{8}\Lambda^2$ of the area belongs to tiles with $|E^c \cap Q_{s'}(y_\alpha)| \ge \frac{1}{8}(s')^2 \ge \frac{1}{8}$. Hence there exists a tile $Q_{s'}(y_0)$ and a vertical sub-rectangle $S' \subset Q_{s'}(y_0)$ such that $A_- := E^c \cap S'$ has $|A_-| = 1/8$ and $\int_{A_-} \tilde{w}_0 \le \int_{Q_{s'}(y_0)} |\tilde{w}_0| \le 16\sqrt{C_0}/\mu$.

Flip $\tilde{u}$ on $A_+$ (to $-1$) and on $A_-$ (to $+1$), setting $\delta u := -2\mathbf{1}_{A_+} + 2\mathbf{1}_{A_-}$. Then $\tilde{u} + \delta u \in \mathcal{A}^m(T_\Lambda^2)$. Since flipping all of $E \cap S$ eliminates interior perimeter in $S$ and adds at most $2\mathcal{H}^1(\partial S)$ (and likewise for $E^c \cap S'$), we have $|D(\tilde{u} + \delta u)| - |D\tilde{u}| \le 32$. For the nonlocal self-energy, $\|\delta u\|_{L^1} = 1$, $\|\delta u\|_{L^2}^2 = 1$, and $\widehat{\delta u}_0 = 0$, so $|\widehat{\delta u}_k| \le \Lambda^{-2}$ for all $k \ne 0$. Splitting the Fourier sum at $|k| = 1$ gives
$$\langle \delta u, (-\Delta + \mu^2)^{-1} \delta u \rangle = \Lambda^2 \sum_{|k| > 1} \frac{|\widehat{\delta u}_k|^2}{|k|^2 + \mu^2} + \Lambda^2 \sum_{0 < |k| \le 1} \frac{|\widehat{\delta u}_k|^2}{|k|^2 + \mu^2} \le \|\delta u\|_{L^2}^2 + \frac{1}{\Lambda^2}\sum_{0 < |k| \le 1} \frac{1}{|k|^2 + \mu^2} \le C_S\bigl(1 + \log(2/\mu)\bigr),$$
uniformly in $\Lambda \ge 2$ (bounding the $4$ modes with $|n| = 1$ by $4/(4\pi^2)$ and the remaining modes by the integral of $(|\xi|^2 + \mu^2)^{-1}$ on $|\xi| \le 2$). Hence
$$0 \le \mathcal{F}_\mu^m(\tilde{u} + \delta u) - \mathcal{F}_\mu^m(\tilde{u}) \le 32 \tilde{J}_\mu + C_S(1 + \log(2/\mu)) + \frac{64\sqrt{C_0}}{\mu} - \frac{5}{256\mu^2},$$
which is strictly negative for all $\mu \in (0, \mu_0]$ for a small absolute constant $\mu_0 > 0$. This proves the claim.

*Step 1: Two-scale boundary-layer screening inequality.* Fix $x \in T_\Lambda^2$ and $\ell \in [1, \Lambda/2]$, let $Q_\ell := Q_\ell(x)$, and set
$$F(\ell) := \tilde{J}_\mu |D\tilde{u}|(Q_\ell) + \int_{Q_\ell} |\tilde{b}|^2\,dy, \qquad g := \tilde{b} \cdot \nu \text{ on } \partial Q_\ell, \qquad G := \int_{\partial Q_\ell} g^2\,ds.$$
Let $\overline{g} := \fint_{\partial Q_\ell} g\,ds$, $\bar{u} := \fint_{Q_\ell} \tilde{u}\,dy$, and $\overline{w}_0 := \fint_{Q_\ell} \tilde{w}_0\,dy$. Integrating $\diver \tilde{b} + \mu^2 \tilde{w}_0 = \tilde{u} - m$ over $Q_\ell$ yields
$$\frac{4\overline{g}}{\ell} = \bar{u} - m - \mu^2 \overline{w}_0. \tag{3.4}$$
We construct an admissible competitor $(u^*, b^*, w^*)$ inside $Q_\ell$ with $\fint_{Q_\ell} u^* = \bar{u}$, $\diver b^* + \mu^2 w^* = u^* - m$ in $Q_\ell$, and $b^* \cdot \nu = g$ on $\partial Q_\ell$, always taking $w^* \equiv \overline{w}_0$ so that $\int_{Q_\ell} \mu^2 (w^*)^2 \le \int_{Q_\ell} \mu^2 \tilde{w}_0^2$ by Jensen's inequality.

- *Subcase 1a (harmonic extension).* Let $u^*$ be parallel stripes of period $1$ and mean $\bar{u}$ inside $Q_\ell$, let $b_{\mathrm{bulk}}$ solve $\diver b_{\mathrm{bulk}} = u^* - \bar{u}$ with $b_{\mathrm{bulk}} \cdot \nu = 0$ on $\partial Q_\ell$, and let $b_{\mathrm{bdry}} = -\nabla \phi_0$ solve $-\Delta \phi_0 = 4\overline{g}/\ell$ with $-\partial_\nu \phi_0 = g$ on $\partial Q_\ell$ and $\fint_{Q_\ell} \phi_0 = 0$. By rescaled trace–Poincaré on $Q_\ell$, $\int_{Q_\ell} |b_{\mathrm{bdry}}|^2 \le C_H \ell G$. Setting $b^* = b_{\mathrm{bulk}} + b_{\mathrm{bdry}}$ and using (3.1) and Jensen's cancellation of $\int_{Q_\ell} \mu^2 \tilde{w}_0^2$ gives
  $$F(\ell) \le C_1 \ell^2 + 2 C_H \ell G. \tag{3.5}$$
  Whenever $|\bar{u}| > 31/32$, Step 0 and (3.4) give $|4\overline{g}/\ell| \ge \frac{31}{32} - \frac{1}{2} - \frac{1}{4} = \frac{7}{32}$, so $(4\ell)^{1/2} G^{1/2} \ge \frac{7}{32}\ell^2$, i.e. $\ell \le 5 G^{1/3}$; inserting this into (3.5) yields $F(\ell) \le C_1 \ell^2 + 10 C_H G^{4/3}$.

- *Subcase 1b ($|\bar{u}| \le 31/32$).* Set $C_d := \max\{1, (128 C_G)^{2/3}\}$ and $d := \max\{1, C_d G^{1/3}\}$. If $d \ge \ell/16$, then either $\ell \le 16$ (so (3.5) gives $F(\ell) \le C_1 \ell^2 + 32 C_H G \le C_1' \ell^2 + C_3 G^{4/3}$) or $\ell \le 16 C_d G^{1/3}$ (so (3.5) gives $F(\ell) \le C_1 \ell^2 + 32 C_H C_d G^{4/3}$). Suppose therefore that $1 \le d < \ell/16$. Let $\psi \in H^1(Q_\ell)$ solve $-\Delta \psi + d^{-2}\psi = 0$ in $Q_\ell$ with $-\partial_\nu \psi = g$ on $\partial Q_\ell$. Rescaling by $d$ ($L_0 := \ell/d > 16$, $\hat{g}(z) = d g(dz)$ with $\|\hat{g}\|_{L^2(\partial Q_{L_0})}^2 = d G$), Lemma 3.1 yields
  $$\int_{Q_\ell} |\nabla \psi|^2\,dy \le 8 d G, \qquad \frac{1}{d^2}\|\psi\|_{L^\infty(Q_\ell)} \le C_G \frac{G^{1/2}}{d^{3/2}} \le C_G C_d^{-3/2} \le \frac{1}{128}.$$
  Also $|4\overline{g}/\ell| \le 2 \ell^{-3/2} G^{1/2} \le 2 (16 d)^{-3/2} G^{1/2} \le \frac{1}{64}$. Define $\rho(y) := \bar{u} - \frac{4\overline{g}}{\ell} - \frac{1}{d^2}\psi(y)$; then $\rho(y) \in [-1, 1]$ everywhere on $Q_\ell$ and $\fint_{Q_\ell} \rho = \bar{u}$. Partition $Q_\ell$ into congruent squares $q_i$ of side $s = \ell/\lfloor \ell \rfloor \in [1, 2)$. On each $q_i$, let $u^*|_{q_i} \in \{-1, 1\}$ be a single vertical cut with $\fint_{q_i} u^* = \fint_{q_i} \rho$, and solve $-\Delta \phi_i = u^* - \rho$ on $q_i$ with $\partial_\nu \phi_i = 0$ on $\partial q_i$. Set $b_{\mathrm{quant}}|_{q_i} := -\nabla \phi_i$. Since $b_{\mathrm{quant}} \cdot \nu = 0$ on $\partial q_i$, gluing produces $\diver b_{\mathrm{quant}} = u^* - \rho$ globally in $Q_\ell$ with $b_{\mathrm{quant}} \cdot \nu = 0$ on $\partial Q_\ell$, and Neumann–Poincaré on each $q_i$ gives $\int_{Q_\ell} |b_{\mathrm{quant}}|^2 \le \frac{16}{\pi^2}\ell^2$, while $|Du^*|(\overline{Q_\ell}) \le C\ell^2$. Setting $b^* := -\nabla \psi + b_{\mathrm{quant}}$ and $w^* \equiv \overline{w}_0$, we have $\diver b^* + \mu^2 w^* = u^* - m$ in $Q_\ell$, $b^* \cdot \nu = g$ on $\partial Q_\ell$, and comparing with $(\tilde{u}, \tilde{b}, \tilde{w}_0)$ via (3.1) and Jensen yields
  $$F(\ell) \le C_1' \ell^2 + 16 d G \le C_1'' \ell^2 + C_3 G^{4/3}.$$

Combining all subcases, since $F'(\ell) \ge \frac{1}{2} G$ a.e. by the coarea formula (and monotonicity of $\ell \mapsto |D\tilde{u}|(Q_\ell)$), we obtain for a.e. $\ell \in [1, \Lambda/2]$:
$$F(\ell) \le C_1'' \ell^2 + C_4 \bigl(F'(\ell)\bigr)^{4/3}. \tag{3.6}$$

*Step 2: Backward ODE integration, $\|\tilde{b}\|_{L^\infty}$, and pointwise $|\mu^2 \tilde{w}_0| \le 1/8$.* Whenever $F(\ell) \ge 2 C_1'' \ell^2$, (3.6) yields $F'(\ell) \ge c_4 F(\ell)^{3/4}$, i.e. $\frac{d}{d\ell}(4 F(\ell)^{1/4}) \ge c_4$ a.e. Choose $M \ge 2 C_1''$ large enough that $M^{1/4} \ge (2 C_1'')^{1/4} + (2 C_1'')^{1/2}/c_4$. Suppose for contradiction that $F(\ell_0) > M \ell_0^2$ for some $\ell_0 \in [1, \Lambda/4]$. If $F(\ell_1) = 2 C_1'' \ell_1^2$ at a first $\ell_1 \in (\ell_0, \Lambda/2]$, then monotonicity of $F$ gives
$$(2 C_1'')^{1/4} \ell_1^{1/2} = F(\ell_1)^{1/4} \ge F(\ell_0)^{1/4} + \frac{c_4}{4}(\ell_1 - \ell_0) > M^{1/4} \ell_0^{1/2} + \frac{c_4}{4}(\ell_1 - \ell_0),$$
contradicting $(2 C_1'')^{1/4} \sqrt{\ell_0 + t} \le (2 C_1'')^{1/4}\ell_0^{1/2} + (2 C_1'')^{1/4}\sqrt{t} \le M^{1/4}\ell_0^{1/2} + \frac{c_4}{4} t$ (by AM–GM) for $t = \ell_1 - \ell_0 > 0$. Thus $F(\ell) > 2 C_1'' \ell^2$ throughout $[\ell_0, \Lambda/2]$, giving
$$C_0^{1/4} \Lambda^{1/2} \ge F(\Lambda/2)^{1/4} \ge \frac{c_4}{4}(\Lambda/2 - \ell_0) \ge \frac{c_4}{16}\Lambda,$$
which is impossible once $\Lambda \ge \Lambda_0 := (16 C_0^{1/4}/c_4)^2 + 4$. Covering $Q_\ell(x)$ for $\ell \in [\Lambda/4, \Lambda]$ by $T_\Lambda^2$ gives
$$\tilde{J}_\mu |D\tilde{u}|(Q_\ell(x)) + \int_{Q_\ell(x)} |\tilde{b}|^2\,dy \le K_0 \ell^2 \qquad \forall x \in T_\Lambda^2,\ \forall \ell \in [1, \Lambda]. \tag{3.7}$$

Next, on any ball $B_2(x)$, set $c_x := \fint_{B_2(x)} \tilde{w}_0$. Then $-\Delta(\tilde{w}_0 - c_x) + \mu^2(\tilde{w}_0 - c_x) = \tilde{u} - m - \mu^2 c_x$, whose right-hand side is bounded in $L^\infty$ by $4$ (since $|\mu^2 \tilde{w}_0| \le 2$ by the maximum principle), while $\|\tilde{w}_0 - c_x\|_{L^2(B_2(x))} \le C \|\tilde{b}\|_{L^2(B_2(x))} \le C\sqrt{K_0}$ by Poincaré and (3.7). Interior $W^{2, 4}$ regularity and $W^{2,4}(B_1) \hookrightarrow C^{1, 1/2}(B_1)$ give
$$\|\tilde{b}\|_{L^\infty(T_\Lambda^2)} = \|\nabla \tilde{w}_0\|_{L^\infty(T_\Lambda^2)} \le K_1. \tag{3.8}$$
Now we upgrade to $|\mu^2 \tilde{w}_0(x)| \le 1/8$ pointwise everywhere (after possibly shrinking $\mu_0$ once in terms of the already-determined $K_1$): if $\tilde{w}_0(x_0) > 1/(8\mu^2)$, then by (3.8) we have $\tilde{w}_0 \ge 1/(16\mu^2)$ on $B_{R'}(x_0)$ with $R' := (16 K_1 \mu^2)^{-1}$. For $\mu \le \mu_0$ small enough that $R' > 16 K_1 + 4$: if any unit square $Q_1 \subset B_{R'}(x_0)$ has $|E \cap Q_1| \ge 1/8$, the exact mass-swap argument of Step 0 (using $A_+ \subset E \cap Q_1$ of area $1/8$ where $\tilde{w}_0 \ge 1/(16\mu^2)$) yields a contradiction; otherwise $|E \cap B_{R'}(x_0)| < \frac{1}{8}|B_{R'}(x_0)|$ (up to boundary squares, $\le \frac{1}{6}|B_{R'}|$), whence $\diver \tilde{b} = \tilde{u} - m - \mu^2 \tilde{w}_0$ integrates over $B_{R'}(x_0)$ to at most $(\frac{5}{6}(-\frac{1}{2}) + \frac{1}{6}(\frac{3}{2}))|B_{R'}| = -\frac{1}{6}|B_{R'}|$, contradicting $\int_{\partial B_{R'}} \tilde{b} \cdot \nu \ge -2\pi R' K_1 = -\frac{2 K_1}{R'}|B_{R'}|$ since $R' > 12 K_1$. Symmetrically $\mu^2 \tilde{w}_0 \ge -1/8$.

*Step 3: Localized volume-fixing field, Euler–Lagrange equation, and $\|\tilde{w}_0\|_{L^\infty}$.* For any $x \in T_\Lambda^2$ and $\ell \ge 1$, integrating $\diver \tilde{b} = \tilde{u} - m - \mu^2 \tilde{w}_0$ over $Q_\ell(x)$ and using $|\mu^2 \tilde{w}_0| \le 1/8$ and (3.8) gives $2|E \cap Q_\ell(x)| \ge (1 + m - \frac{1}{8})\ell^2 - 4 K_1 \ell \ge \frac{1}{4}\ell^2$ once $\ell \ge 32 K_1$. With a smooth cutoff $\chi_x \in C^\infty_c(Q_{2\ell}(x); [0, 1])$ equal to $1$ on $Q_\ell(x)$ and an even mollifier $\vartheta_\varepsilon$, set $X_x := -\chi_x (\vartheta_\varepsilon * \tilde{b}) = \chi_x \nabla(\vartheta_\varepsilon * \tilde{w}_0)$. Since $\tilde{u} - m - \mu^2 \tilde{w}_0 \ge \frac{1}{2} - \frac{1}{8} = \frac{3}{8}$ on $E$, repeating Step 2 of Reggiani (`arXiv:2612.39434v1`, Lemma 5.3) with (3.7)–(3.8) yields admissible $\ell, \varepsilon > 0$ such that
$$\|X_x\|_{L^\infty} + \|DX_x\|_{L^\infty} \le C, \qquad \left|\int_{\partial^* E} X_x \cdot \nu_E \,ds\right| = \left|\int_E \diver X_x \,dy\right| \ge c_0 \ell^2 \qquad \forall x \in T_\Lambda^2. \tag{3.9}$$
The first variation of $\mathcal{F}_\mu^m$ under volume-preserving diffeomorphisms yields a Lagrange multiplier $\nu_{\mathrm{EL}} \in \mathbb{R}$ such that, setting $\tilde{v}_{\mathrm{EL}} := \tilde{w}_0 - \nu_{\mathrm{EL}}/4$,
$$2 \tilde{J}_\mu \int_{\partial^* E} \diver_\Gamma X\,ds + 4 \int_{\partial^* E} \tilde{v}_{\mathrm{EL}}\, X \cdot \nu_E \,ds = 0 \qquad \forall X \in C^1(T_\Lambda^2; \mathbb{R}^2). \tag{3.10}$$
Testing (3.10) with $X = X_x$ and writing $\tilde{v}_{\mathrm{EL}}(y) = \tilde{v}_{\mathrm{EL}}(x) + (\tilde{v}_{\mathrm{EL}}(y) - \tilde{v}_{\mathrm{EL}}(x))$, where $|\tilde{v}_{\mathrm{EL}}(y) - \tilde{v}_{\mathrm{EL}}(x)| \le 2\sqrt{2}\ell K_1$ on $Q_{2\ell}(x)$ by (3.8), we obtain from (3.7) and (3.9):
$$4 c_0 \ell^2 |\tilde{v}_{\mathrm{EL}}(x)| \le C \bigl(2 \tilde{J}_\mu + \ell K_1\bigr) P(E; Q_{2\ell}(x)) \le C' \ell^2 \implies \|\tilde{v}_{\mathrm{EL}}\|_{L^\infty(T_\Lambda^2)} \le C_7.$$
Since $\fint_{T_\Lambda^2} \tilde{w}_0 = 0$, this immediately gives $|\nu_{\mathrm{EL}}| \le 4 C_7$ and $\|\tilde{w}_0\|_{L^\infty(T_\Lambda^2)} \le 2 C_7$.

*Step 4: Uniform $(\Lambda_1, r_0)$-minimality, $C^{3,\alpha}$ regularity, reach, and inradius.* Fix $x \in T_\Lambda^2$, $r \le r_0$, and $F \subset T_\Lambda^2$ with $E \triangle F \subset\subset B_r(x)$ and $P(F; B_r(x)) \le P(E; B_r(x))$. Using the localized flow $\Phi_t = \mathrm{id} + t X_x$ (supported in $Q_{2\ell}(x)$) exactly as in Step 4 of Reggiani (`arXiv:2612.39434v1`, Lemma 5.3), for $r_0$ admissible and small there exists $|t| \le C|E \triangle F|\ell^{-2}$ such that $G := \Phi_t(F)$ satisfies $|G| = |E|$, $E \triangle G \subset Q_{2\ell}(x)$, $P(G; T_\Lambda^2) \le P(F; T_\Lambda^2) + C|E \triangle F|$, and $|E \triangle G| \le C|E \triangle F|$. For the nonlocal term, using $(-\Delta + \mu^2)^{-1} \le (-\Delta)^{-1}$ on zero-mean functions and Poincaré on $Q_{2\ell}(x)$,
$$\begin{aligned}
N_\mu(u_G) - N_\mu(\tilde{u}) &= 2\int_{T_\Lambda^2} \tilde{w}_0 (u_G - \tilde{u}) + \int_{T_\Lambda^2} (u_G - \tilde{u})(-\Delta + \mu^2)^{-1}(u_G - \tilde{u}) \\
&\le 4\|\tilde{w}_0\|_{L^\infty} |E \triangle G| + C\ell^2 \|u_G - \tilde{u}\|_{L^2}^2 \le C |E \triangle F|.
\end{aligned}$$
By minimality of $\tilde{u}$, $E$ is a $(\Lambda_1, r_0)$-minimizer of the perimeter with admissible $\Lambda_1, r_0$. In dimension $d = 2$, $(\Lambda_1, r_0)$-minimizers have empty singular set, so compactness and $\varepsilon$-regularity (Steps 5–8 of Reggiani, Lemma 5.3), Schauder bootstrap on $\tilde{J}_\mu H + 2\tilde{v}_{\mathrm{EL}} = 0$, and Li–Nirenberg regularity for $-\Delta(\partial_k \tilde{w}_0) = \diver(\tilde{u} e_k) - \mu^2 \partial_k \tilde{w}_0$ yield uniform $C^{3,\alpha}$ bounds $\|H\|_{L^\infty(\Gamma)} + \|\nabla^\Gamma H\|_{L^\infty(\Gamma)} + \|D\tilde{b}\|_{L^\infty} \le K$ and uniform two-sided reach $\rho > 0$. Finally, on any ball $B_r(x) \subset E$, $\diver \tilde{b} = (1-m) - \mu^2 \tilde{w}_0 \ge 3/8$, so $\frac{3}{8}|B_r| \le K|\partial B_r| = \frac{2K}{r}|B_r| \implies r \le 16K/3$ (and symmetrically for $E^c$). Setting $\Lambda_* := \max\{\Lambda_0, 4\ell\}$ completes the proof. $\square$

### 3.2 Moderate and Deep Screening ($P \in [\mu_0, \infty)$, Unrescaled $\lambda = 1$)

Now fix $\mu_0 > 0$ from Proposition 3.2 and consider $P \in [\mu_0, \infty)$ in unrescaled $\lambda = 1$ variables. Notice that for $m \in [0, 1/2]$, $J = J_1(P) \in [J_{\min}, 1)$ with $J_{\min} := \inf_{m \in [0, 1/2]} J_1(\mu_0) > 0$.

**Proposition 3.3 (Uniform regularity for moderate and deep screening, $P \in [\mu_0, \infty)$).** *There exist constants $L_0, \rho, K > 0$ (depending only on $\mu_0$, **completely independent** of $P \in [\mu_0, \infty)$, $m \in [0, 1/2]$, and $L$) such that for every $P \ge \mu_0$, every $m \in [0, 1/2]$, every $L \ge L_*(P) := \max\{L_0, 2 P\}$, and every global minimizer $u \in \mathcal{A}^m(T_L^2)$ of $E_{1, J_1(P)}^m$, there exists $\nu_{\mathrm{EL}} \in \mathbb{R}$ with $|\nu_{\mathrm{EL}}| \le K$ such that*
$$J_1(P) H + 2 v = \nu_{\mathrm{EL}} \quad \text{on } \Gamma, \qquad \|v\|_{L^\infty} + \|b\|_{L^\infty} + \|Db\|_{L^\infty} \le K,$$
*and the periodic lift of $\Gamma = \partial E$ is a $C^{3,\alpha}$ curve ($\forall \alpha < 1$) with two-sided reach at least $\rho$ and $\|H\|_{L^\infty(\Gamma)} + \|\nabla^\Gamma H\|_{L^\infty(\Gamma)} \le K$.*

*Proof.* All constants $C, c > 0$ below depend only on $\mu_0$.

*Step 1: Maximum principle, elliptic regularity, and local perimeter bound.* By the maximum principle for $(-\Delta + 1) v = u$, $\|v\|_{L^\infty(T_L^2)} \le 1$. Since $-\Delta v = u - v \in [-2, 2]$, interior $W^{2, p}$ estimates on unit balls give $\|v\|_{C^{1, \gamma}(T_L^2)} \le C_0$ (for fixed $\gamma = 1/2$) and $\|b\|_{L^\infty(T_L^2)} \le C_0$, for **every** binary function $u$. Next, for any square $Q_\ell(x)$ ($\ell \ge 1$), replacing $u$ inside $Q_\ell(x)$ by a straight cut of the same volume produces a competitor $u^*$ with $|Du^*|(\overline{Q_\ell(x)}) \le 10\ell$ and
$$N_1(u^*) - N_1(u) = \frac{1}{L^2}\Bigl(2\langle v, u^* - u\rangle + \langle u^* - u, (-\Delta + 1)^{-1}(u^* - u)\rangle\Bigr) \le \frac{1}{L^2}\bigl(4\ell^2 + 4\ell^2\bigr) = \frac{8\ell^2}{L^2},$$
using $\|v\|_{L^\infty} \le 1$ and $\|(-\Delta + 1)^{-1}\|_{L^2 \to L^2} \le 1$. By minimality of $u$ and $J \ge J_{\min}$,
$$|Du|(Q_\ell(x)) \le 10\ell + \frac{8}{J_{\min}}\ell^2 \le C_1 \ell^2 \qquad \forall x \in T_L^2,\ \forall \ell \ge 1. \tag{3.11}$$

*Step 2: Global flux identity and elementary 2-torus isoperimetric bound.* For $L \ge 2 P$, let $N := \lfloor L/P \rfloor \ge 2$ and compare $u$ with $N$ parallel biased stripes of period $P' := L/N \in [P, 2P]$. Since $T_1$ is strictly increasing and concave, $J_1(P) = 2(T_1(P) - P T_1'(P)) < 2 T_1(P) \le 2 T_1(P')$, whence
$$E_{1, J_1(P)}^m(u) \le S_{1, J_1(P)}(m, P') = 1 + \frac{4 J_1(P) - 8 T_1(P')}{P'} < 1. \tag{3.12}$$
Integrating $-\Delta v + v = u$ over $T_L^2$ gives $\int_{T_L^2} (u - v) = 0$, so $\int_E (1 - v) = \int_{E^c}(1 + v) = \frac{1}{2}\int_{T_L^2} u(u - v) = \frac{1}{2}(L^2 - L^2 N_1(u))$. By the divergence theorem on $E$ and (3.12),
$$\int_{\partial^* E} b \cdot \nu_E \,ds = \int_E (1 - v)\,dx = \frac{L^2}{2}\bigl(1 - E_{1, J_1(P)}^m(u)\bigr) + \frac{J}{2}|Du|(T_L^2) > J\, P(E; T_L^2). \tag{3.13}$$
Furthermore, since $|E| = \frac{1+m}{2} L^2 \in [\frac{1}{4} L^2, \frac{3}{4} L^2]$, an elementary slicing argument gives $P(E; T_L^2) \ge L/2$: let $a_1, b_1, c_1$ be the 1D measures of vertical circles $\{x_1\} \times (\mathbb{R}/L\mathbb{Z})$ contained in $E$, contained in $E^c$, or meeting both; if $a_1 > 0$ and $b_1 > 0$ then every horizontal circle meets both $E$ and $E^c$, giving $P(E; T_L^2) \ge 2L$, whereas if $b_1 = 0$ then $c_1 L \ge |E^c| \ge L^2/4$ and vertical slicing gives $P(E; T_L^2) \ge 2 c_1 \ge L/2$ (and symmetrically if $a_1 = 0$). Thus
$$P(E; T_L^2) \ge \frac{L}{2}. \tag{3.14}$$

*Step 3: Global mollified volume-fixing field, Lagrange multiplier, and uniform $(\Lambda_1, r_0)$-minimality.* Since $\|b\|_{C^{0, 1/2}(T_L^2)} \le C_0$, fix an even mollifier $\vartheta_{\varepsilon_0}$ with $\varepsilon_0 > 0$ depending only on $\mu_0$ such that $\|(\vartheta_{\varepsilon_0} * b) - b\|_{L^\infty} \le J_{\min}/4$, and set $X := \vartheta_{\varepsilon_0} * b$. Then $\|X\|_{L^\infty} + \|DX\|_{L^\infty} \le C_2$, and by (3.13),
$$\int_{\partial^* E} X \cdot \nu_E \,ds \ge \frac{3 J}{4} P(E; T_L^2). \tag{3.15}$$
Testing the weak Euler–Lagrange equation $2 J \int_{\partial^* E} \diver_\Gamma X + 4\int_{\partial^* E} v\, X \cdot \nu_E = \nu_{\mathrm{EL}} \int_{\partial^* E} X \cdot \nu_E$ with this global field $X$ cancels $P(E; T_L^2)$ from both sides and yields $|\nu_{\mathrm{EL}}| \le C_3$.

To prove uniform $(\Lambda_1, r_0)$-minimality, fix $x \in T_L^2$, $r \le r_0 \le 1/4$, and $F$ with $E \triangle F \subset\subset B_r(x)$ and $P(F; B_r(x)) \le P(E; B_r(x))$. Choose a smooth cutoff $\eta_x$ equal to $0$ on $B_1(x)$ and $1$ outside $B_2(x)$, and set $X_x := \eta_x X$. By (3.11) and (3.14), once $L \ge L_0 := 16 C_0 C_1 / J_{\min} + 10$, we have $\bigl|\int_{\partial^* E \cap B_2(x)} X \cdot \nu_E\bigr| \le C_0 P(E; B_2(x)) \le C_0 C_1 \le \frac{J}{4} P(E; T_L^2)$, so (3.15) gives
$$g'(0) := \int_{\partial^* E} X_x \cdot \nu_E \,ds \ge \frac{J}{2} P(E; T_L^2).$$
Consider $\Phi_t := \mathrm{id} + t X_x$ and $g(t) := |\Phi_t(F)| = |F| + t g'(0) + t^2 \int_F \det(DX_x)\,dy$. Crucially, by (3.14),
$$\frac{\left|\int_F \det(DX_x)\,dy\right|}{g'(0)^2} \le \frac{C_2' L^2}{(J_{\min}/2)^2 (L/2)^2} = \frac{16 C_2'}{J_{\min}^2} = O(1),$$
completely independent of $L$ and $P$! Setting $\delta := |E| - |F|$ ($|\delta| \le \pi r_0^2$), for an absolute small $r_0 > 0$ there exists $t$ with $|t| \le \frac{4|\delta|}{J_{\min} P(E; T_L^2)}$ such that $|t|\|DX_x\|_{L^\infty} \le 1/4$ and $G := \Phi_t(F)$ satisfies $|G| = |E|$. Since $\Phi_t = \mathrm{id}$ on $B_1(x)$, $P(E; T_L^2)$ cancels in both the perimeter and $L^1$ displacement bounds:
$$P(G; T_L^2) \le P(F; T_L^2) + |t|\|DX_x\|_{L^\infty} P(E; T_L^2) \le P(F; T_L^2) + C |E \triangle F|,$$
$$|E \triangle G| \le |E \triangle F| + 2|t|\|X_x\|_{L^\infty} P(E; T_L^2) \le C |E \triangle F|,$$
and $|N_1(u_G) - N_1(u)| \le L^{-2}\bigl(2\|v\|_{L^\infty}\|u_G - u\|_{L^1} + \|u_G - u\|_{L^2}^2\bigr) \le 8 L^{-2} |E \triangle G| \le C L^{-2} |E \triangle F|$. By minimality of $u$, $P(E; T_L^2) \le P(F; T_L^2) + \Lambda_1 |E \triangle F|$ with $\Lambda_1, r_0$ depending only on $\mu_0$.

*Step 4: Regularity bootstrap and uniform reach.* Identical to Step 4 of Proposition 3.2 (compactness $\varepsilon$-regularity of $(\Lambda_1, r_0)$-minimizers in $d = 2$, Schauder $C^{3,\alpha}$ bootstrap on $J H + 2 v = \nu_{\mathrm{EL}}$, Li–Nirenberg regularity for $-\Delta(\partial_k v) = \diver(u e_k) - \partial_k v$, and graph curvature reach bound $\rho = \min\{1/K, r_1/16\}$). $\square$

---

## Section 4: Modified 2D Total-Curvature Cancellation and Absorption Estimates

### 4.1 2D Curvature Cancellation with Thick-Ball Cutoff

We now prove a quantitative 2D generalization of Reggiani's slab-collapsing curvature lemma (`arXiv:2612.39434v1`, Lemma 5.5) that removes the global inradius assumption and tracks the exact dependence on the cutoff radius $R \ge 1$. Note that in $d = 2$, the second fundamental form $\mathrm{B}_\Gamma$ is a scalar equal to the signed curvature $H$, so $|\mathrm{B}_\Gamma| = |H|$ and $|\nabla^\Gamma \mathrm{B}_\Gamma| = |\nabla^\Gamma H|$.

**Lemma 4.1 (2D curvature cancellation with thick-ball cutoff).** *Let $\Omega \subset T_L^2$ be an open set with $C^3$ boundary $\Gamma = \partial \Omega$ satisfying $\|H\|_{L^\infty(\Gamma)} + \|\nabla^\Gamma H\|_{L^\infty(\Gamma)} \le M$ and having periodic lift of two-sided reach at least $\rho > 0$. Fix any radius $R \ge 1$, let $Z_{\mathrm{thick}} := \{x \in \Omega : \operatorname{dist}(x, \Gamma) \ge R\}$, and let $\mathcal{Q} = \{\bar{z}_1, \dots, \bar{z}_{N_{\mathrm{thick}}}\} \subset Z_{\mathrm{thick}}$ be any maximal $2R$-separated subset (so the balls $B_{R/2}(\bar{z}_j) \subset \Omega$ are pairwise disjoint and at distance at least $R/2$ from $\Gamma$). Set $\mathcal{K} := \int_\Gamma (H^2 + |\nabla^\Gamma H|^2)\,ds$. Then*
$$\left|\int_\Gamma H\,ds\right| \le C(\rho, M)\Bigl(R^4 \mathcal{K} + R^2 |\mathcal{Q}|^{1/2} \mathcal{K}^{1/2} + R |\mathcal{Q}|\Bigr), \tag{4.1}$$
*where $C(\rho, M) > 0$ depends only on $\rho$ and $M$ (independent of $L$ and $R \ge 1$).*

*Proof.* By $C^3$ approximation we may assume $\Gamma$ is smooth. Fix the dimensional constant $\theta_0 \in (0, 1/100]$ from Reggiani (`arXiv:2612.39434v1`, Lemma 5.5), and set
$$S := \frac{32(R + \rho + 1)}{\theta_0} \asymp R, \qquad \varepsilon := \frac{\theta_0}{100 S} \asymp R^{-1}, \qquad r_* := \frac{\varepsilon}{16 M} \asymp R^{-1}.$$
By periodically tiling $\Omega$ from $T_L^2$ to $T_{k_0 L}^2$ with $k_0 L \ge 1000 S$ (which multiplies both sides of (4.1) by $k_0^2$, replacing $\mathcal{Q}$ by its $k_0^2$ periodic copies), we may assume $L \ge 1000 S$. All constants $C$ below depend only on $\rho$ and $M$.

*Area density and bad sets.* With $r_0 := \frac{1}{2}\min\{\rho, 1/M\}$ (independent of $R$), the tubular-neighborhood volume bound gives $\mathcal{H}^1(\Gamma \cap B_a(x)) \le C a^2$ for every $x \in T_L^2$ and $r_0 \le a \le 100 S$. Let $Z_{\mathrm{curv}} := \{x \in \Gamma : |H(x)| \ge \varepsilon\}$, and pick a maximal $6 r_*$-separated subset $\mathcal{P} = \{\bar{x}_1, \dots, \bar{x}_{N_{\mathrm{curv}}}\} \subset Z_{\mathrm{curv}}$. On each disjoint sheet $U_j \subset \Gamma \cap B_{3 r_*}(\bar{x}_j)$ of length at least $4 r_*$, $|H| \ge \varepsilon/2$, so
$$N_{\mathrm{curv}} \cdot (4 r_*) \cdot \frac{\varepsilon^2}{4} \le \int_\Gamma H^2\,ds \le \mathcal{K} \implies N_{\mathrm{curv}} \le C R^3 \mathcal{K}.$$
Define the combined bad set $\widetilde{\mathcal{P}} := \mathcal{P} \cup \mathcal{Q}$ and $\delta(x) := \operatorname{dist}(x, \widetilde{\mathcal{P}})$ (with $\delta \equiv +\infty$ if $\widetilde{\mathcal{P}} = \emptyset$). By the area density bound at radius $a = 80 S \asymp R$:
$$\mathcal{H}^1\bigl(\Gamma \cap \{\delta \le 80 S\}\bigr) \le \sum_{p \in \mathcal{P}} \mathcal{H}^1(\Gamma \cap B_{80 S}(p)) + \sum_{z \in \mathcal{Q}} \mathcal{H}^1(\Gamma \cap B_{80 S}(z)) \le C\bigl(R^5 \mathcal{K} + R^2 |\mathcal{Q}|\bigr). \tag{4.2}$$

*Thin slabs away from $\widetilde{\mathcal{P}}$.* If $y_0 \in \Gamma$ satisfies $\delta(y_0) \ge 40 S$, then $|H| < \varepsilon$ on $\Gamma \cap B_{20 S}(y_0)$. Moreover, along the inward normal ray $x(\tau) = y_0 - \tau \nu_\Omega(y_0)$, the maximal radius $\tau^* := \sup\{\tau \ge 0 : \operatorname{dist}(x(\tau), \Gamma) = \tau\}$ must satisfy $\tau^* \le R$: otherwise $z_0 := x(R) \in Z_{\mathrm{thick}}$, so maximality of $\mathcal{Q}$ gives $\operatorname{dist}(z_0, \mathcal{Q}) < 2R$, implying $\delta(y_0) \le R + 2R = 3R < 40 S$, contradiction. Similarly, every $\xi \in \Omega_g := \Omega \cap \{\delta > 50 S\}$ has $\operatorname{dist}(\xi, \Gamma) < R$ (else $\xi \in Z_{\mathrm{thick}} \implies \delta(\xi) < 2R < 50 S$), so its nearest point $y_0 \in \Gamma$ satisfies $\delta(y_0) > 50 S - R > 40 S$. Hence Steps 2–3 of Reggiani (`arXiv:2612.39434v1`, Lemma 5.5) apply verbatim without any global inradius assumption, producing the smooth middle curve $\mathcal{S} = \{\xi \in \Omega_g : d_0(\xi) = d_1(\xi)\}$ with closest-point diffeomorphisms $\pi_i : \mathcal{S} \to F_i$ and normal graph parametrizations $X_i(\sigma) = \sigma + h_i(\sigma) \nu_{\mathcal{S}}(\sigma)$ ($i = 0, 1$, $|h_i| \le 4R$, $|\nabla h_i| \le C\theta_0$, Jacobians in $[c, C]$).

*Explicit $R$-dependence of normal-graph curvatures.* On $\mathcal{S}$, because $d_i |H| \le 4R\varepsilon \le 1/2$, we have $|\mathrm{B}_{\mathcal{S}}(\sigma)| \le C\sum_{i=0,1} |H(\pi_i(\sigma))| \le C\varepsilon$ and $|\nabla^{\mathcal{S}}\mathrm{B}_{\mathcal{S}}(\sigma)| \le C\sum_{i=0,1}(|\nabla^\Gamma H| + |H|)(\pi_i(\sigma))$ with constants independent of $R$. In the normal-graph curvature identity (Step 4 of Reggiani, Lemma 5.5), the term $h_i (\nabla^{\mathcal{S}}_\tau \mathrm{B}_{\mathcal{S}})(\tau', w)$ carries a single factor $|h_i| \le 4R$, yielding for any normal graph $G_h$ ($|h| \le 5R$, $|\nabla h| \le 1/10$):
$$|\mathrm{B}_{G_h}| \le C\bigl(|D^2 h| + |\mathrm{B}_{\mathcal{S}}| + R|\nabla^{\mathcal{S}}\mathrm{B}_{\mathcal{S}}|\bigr), \qquad |D^2 h| \le C\bigl(|\mathrm{B}_{G_h}| + |\mathrm{B}_{\mathcal{S}}| + R|\nabla^{\mathcal{S}}\mathrm{B}_{\mathcal{S}}|\bigr).$$
In particular, $|D^2 h_i| \le C R \Theta$ where $\Theta(\sigma) := \sum_{i=0,1}[(|H| + |\nabla^\Gamma H|)(\pi_i(\sigma)) + |H|(X_i(\sigma))]$ satisfies $\int_{\mathcal{S}} \Theta^2\,ds \le C \mathcal{K}$.

*Slab collapse and Gauss–Bonnet invariance in $d = 2$.* Define the smooth cutoff $\chi = \vartheta(\tilde{\delta}/S)$ as in Step 5 of Reggiani (Lemma 5.5), with $\chi = 0$ on $\{\delta \le 59 S\}$, $\chi = 1$ on $\{\delta \ge 71 S\}$, $|\nabla^{\mathcal{S}}\chi| \le C/S \le C R^{-1}$, and $|D^2_{\mathcal{S}}\chi| \le C/S^2 + |\nabla\chi||\mathrm{B}_{\mathcal{S}}| \le C R^{-2}$. For $t \in [0, 1)$, collapse $\Gamma^{\mathrm{mov}} = \Gamma \cap \{\delta > 55 S\}$ via $h_{i,t} = (1 - t\chi) h_i$ while keeping $\Gamma^{\mathrm{fix}} = \Gamma \cap \{\delta \le 55 S\}$ fixed, producing the smooth embedded curves $\Gamma_t = \Phi_t(\Gamma)$. On the transition region $\mathcal{S}^{\mathrm{tr}} := \mathcal{S} \cap \{\delta < 71 S\}$ (which embeds via $X_i$ into $\Gamma \cap \{\delta \le 75 S\}$, so $\mathcal{H}^1(\mathcal{S}^{\mathrm{tr}}) \le C(R^5 \mathcal{K} + R^2 |\mathcal{Q}|)$ by (4.2)):
$$|D^2 h_{i,t}| \le |D^2 h_i| + 2|\nabla^{\mathcal{S}}\chi||\nabla h_i| + |h_i||D^2_{\mathcal{S}}\chi| \le C\bigl(R\Theta + R^{-1}\bigr),$$
and hence $|H_t(\Phi_t(X_i(\sigma)))| \le C(R\Theta(\sigma) + R^{-1})$ on $\mathcal{S}^{\mathrm{tr}}$.

Because $d = 2$, Reilly's variation formula $\frac{d}{dt}\int_{\Gamma_t} H_t\,ds = \int_{\Gamma_t} (H_t^2 - |\mathrm{B}_t|^2) V_t\,ds = 0$ vanishes identically (Gauss–Bonnet invariance!), so $\int_\Gamma H\,ds = \int_{\Gamma_t} H_t\,ds$ for all $t \in [0, 1)$. Splitting $\Gamma_t$ into $\Gamma^{\mathrm{fix}}$, the transition part over $\mathcal{S}^{\mathrm{tr}}$, and the collapsed part over $\mathcal{S} \cap \{\delta \ge 71 S\}$ (whose total curvature converges to $0$ as $t \uparrow 1$ by cancellation of opposite orientations on $\mathcal{S}$):
- On $\Gamma^{\mathrm{fix}}$, Cauchy–Schwarz and (4.2) give
  $$\left|\int_{\Gamma^{\mathrm{fix}}} H\,ds\right| \le \bigl(\mathcal{H}^1(\Gamma^{\mathrm{fix}})\bigr)^{1/2} \mathcal{K}^{1/2} \le C\bigl(R^{5/2} \mathcal{K} + R |\mathcal{Q}|^{1/2} \mathcal{K}^{1/2}\bigr).$$
- On the transition part over $\mathcal{S}^{\mathrm{tr}}$, Cauchy–Schwarz on $R\Theta$ and $L^1$ on $R^{-1}$ give
  $$\int_{\Phi_t(X_i(\mathcal{S}^{\mathrm{tr}}))} |H_t|\,ds \le C R \bigl(\mathcal{H}^1(\mathcal{S}^{\mathrm{tr}})\bigr)^{1/2} \mathcal{K}^{1/2} + C R^{-1} \mathcal{H}^1(\mathcal{S}^{\mathrm{tr}}) \le C\bigl(R^{7/2} \mathcal{K} + R^2 |\mathcal{Q}|^{1/2} \mathcal{K}^{1/2} + R^4 \mathcal{K} + R |\mathcal{Q}|\bigr).$$
Letting $t \uparrow 1$ and using $R \ge 1$ yields (4.1). $\square$

### 4.2 Uniform Collar and Flux Absorption Estimates

We now control $\mathcal{K} = \int_\Gamma (H^2 + |\nabla^\Gamma H|^2)\,ds$ and $|\mathcal{F}(u)|$ in terms of the nonnegative defect $\mathcal{D}(u) = \mathcal{I}(u) + \mathcal{H}(u) + \mathcal{W}(u)$ across all three screening regimes.

**Proposition 4.2 (Uniform absorption estimate across all $P \in (0, \infty)$).** *Let $\mu_0 > 0$ be as in Proposition 3.2, and let $u \in \mathcal{A}^m(T_L^2)$ ($m \in [0, 1/2]$) be a global minimizer of $E_{1, J_1(P)}^m$ on $T_L^2$ with $L \ge L_*(P)$ (where $L_*(P) = P \Lambda_*$ for $P \le \mu_0$ and $L_*(P) = \max\{L_0, 2P\}$ for $P > \mu_0$). Then:*
1. *(Deep screening, $P \ge 10$)* *There exists an absolute constant $C_{\mathrm{deep}} > 0$ (independent of $P \ge 10$, $m \in [0, 1/2]$, and $L$) such that with $b = \frac{1-m}{2} P$,*
   $$|\mathcal{F}(u)| \le C_{\mathrm{deep}}\, b^2 e^{-b/5}\, \mathcal{D}(u). \tag{4.3}$$
2. *(Moderate screening, $P \in [\mu_0, P_1]$ for any fixed $P_1 \ge 10$)* *There exists $C_{\mathrm{mid}} = C(\mu_0, P_1) > 0$ (independent of $P, m, L$) such that*
   $$|\mathcal{F}(u)| \le C_{\mathrm{mid}}\, |m|\, \mathcal{D}(u). \tag{4.4}$$
3. *(Weak screening, $P \in (0, \mu_0]$)* *There exists an absolute constant $C_{\mathrm{weak}} > 0$ (independent of $P \in (0, \mu_0]$, $m \in [0, 1/2]$, and $L$) such that*
   $$|\mathcal{F}(u)| \le C_{\mathrm{weak}}\, |m|\, \mathcal{D}(u). \tag{4.5}$$

*Proof.* We present the proof in unrescaled $\lambda = 1$ variables for Cases (1) and (2) ($P \ge \mu_0$, using Proposition 3.3 with constants $\rho, K$ depending only on $\mu_0$), and note at the end the identical rescaled version for Case (3) ($P = \mu \in (0, \mu_0]$, using Proposition 3.2 with constants $\rho, K, R$). All constants $C > 0$ below are independent of $L$ and $m \in [0, 1/2]$, and independent of $P \ge 10$ in Case (1) (or $P \in [\mu_0, P_1]$ in Case (2)).

*Step 1: Boundary mismatch.* By Lemma 2.1(1), $\bar{\beta}(r) \ge r/A$ and $1 - \bar{\beta}(r) \ge \frac{1}{2}(1 - r/A)^2$ for all $r \in [0, A]$. Exactly as in Step 1 of Reggiani (`arXiv:2612.39434v1`, Proposition 5.4), pointwise on $\Gamma$ this gives $|b - A\nu|^2 \le 4 A(A + K)(1 - \bar{\beta}(|b|) n \cdot \nu) + (|b| - A)_+^2$, and integrating $(|b|^2 - A^2)_+$ along the outer tubular neighborhood $U_h := \{y + t\nu(y) : y \in \Gamma,\, 0 < t < h\} \subset E^c$ with $h := \min\{\rho/2, A/(16 K), b/8\}$ (uniformly bounded below since $A \ge c(\mu_0)$ and $b \ge \mu_0/4$) gives
$$\int_\Gamma |b - A\nu|^2\,ds \le C\bigl(\mathcal{I}(u) + \mathcal{H}(u)\bigr). \tag{4.6}$$

*Step 2: Tangential Euler–Lagrange gradient.* Differentiating $J H + 2 v = \nu_{\mathrm{EL}}$ along $\Gamma$ gives $J \nabla^\Gamma H = 2 b_{\tan} = 2(b - A\nu)_{\tan}$. Since $J \ge J_{\min}$, (4.6) implies
$$\int_\Gamma |\nabla^\Gamma H|^2\,ds \le \frac{4}{J^2}\int_\Gamma |b - A\nu|^2\,ds \le C\bigl(\mathcal{I}(u) + \mathcal{H}(u)\bigr). \tag{4.7}$$

*Step 3: Exact 1D collar field $Z$.* Define the good boundary set $\Gamma' := \{y \in \Gamma : |b(y) - A\nu(y)| \le A/16\}$, so $\mathcal{H}^1(\Gamma \setminus \Gamma') \le 256 A^{-2}\int_\Gamma |b - A\nu|^2 \le C \mathcal{D}(u)$ by (4.6). On $U_h \subset E^c$, let $B_-(t) := A \sinh(b/2 - t)/\sinh(b/2)$ be the exact 1D negative-phase profile solving $B_-'(t) = -\mathcal{C}_-(B_-(t))$ with $B_-(0) = A$. Since $0 \le -B_-'(t) \le 1 + c \le 2$ and $h \le A/(16 K)$ ($K \ge 2$), we have $\frac{15}{16} A \le B_-(t) \le A$ on $[0, h]$. Set
$$Z(x) := b(x) - B_-(t)\,\nu(y), \qquad x = y + t\nu(y) \in \overline{U_h}.$$
For $y \in \Gamma'$ and $t \in [0, h]$, $|Z(x)| \le \frac{A}{16} + K h + \frac{A}{16} \le \frac{3A}{16}$, whence $\frac{3}{4} A \le |b(x)| \le \frac{5}{4} A$ and $|n(x) - \nu(y)| \le \frac{3}{A}|Z(x)|$. On $r \in [\frac{3}{4} A, \frac{5}{4} A]$, $\mathcal{C}_-(r) \in [\frac{3}{4} A, 2]$ and all three positive weights in (2.12) ($\omega_- r^2 / \mathcal{C}_-$, $\Delta_- + f_-$, and the cross-term ratio $\frac{\omega_- r^2}{2\mathcal{C}_-} < 1$) are uniformly bounded above and below away from $0$ (by Lemma 2.1(3) and the explicit $P \to \infty$ limits $\omega_- r^2 / \mathcal{C}_- \to 1$, $f_- \to 1/2$, $\Delta_- \to 1/4$). Therefore, by (2.12) and Cauchy–Schwarz,
$$|\eta_-(x)|^2 + |Db(x) - \hat{u}(x)\, n(x) \otimes n(x)|^2 \le C\, W_-(x) \qquad \forall y \in \Gamma',\ t \in (0, h). \tag{4.8}$$
Moreover, recalling $\hat{u} = -\mathcal{C}_-(|b|) - \eta_-$ on $E^c$ and noting that $\mathcal{C}_-$ is $1$-Lipschitz everywhere on $[0, \infty)$ ($0 \le \mathcal{C}_-'(r) \le 1$),
$$\begin{aligned}
\partial_t\bigl[Z(y + t\nu(y))\bigr] &= Db(x)\nu(y) + \mathcal{C}_-(B_-(t))\nu(y) \\
&= \bigl(Db(x) - \hat{u}\, n\otimes n\bigr)\nu(y) - \eta_-(x)(n\cdot\nu)n + \mathcal{C}_-(|b|)\bigl(\nu - (n\cdot\nu)n\bigr) + \bigl(\mathcal{C}_-(B_-(t)) - \mathcal{C}_-(|b|)\bigr)\nu,
\end{aligned}$$
whence $|\partial_t Z| \le |Db - \hat{u}\, n\otimes n| + |\eta_-| + (\frac{6}{A} + 1)|Z|$. Shrinking $h$ if necessary so that $h(\frac{6}{A} + 1) \le 1/4$, integrating in $t$, squaring, and integrating over $\Gamma$ using (4.6) and (4.8) yields
$$\int_\Gamma \int_0^h |Z(x)|^2\,dt\,ds + \int_{\Gamma'}\int_0^h \bigl(|Db - \hat{u}\, n\otimes n|^2 + |\eta_-|^2\bigr)\,dt\,ds + \mathcal{H}^1(\Gamma \setminus \Gamma') \le C\,\mathcal{D}(u). \tag{4.9}$$

*Step 4: $L^2$ bound on $H$.* Exactly as in Step 4 of Reggiani (`arXiv:2612.39434v1`, Proposition 5.4), differentiating $b(x) = (B_-(t) + Z(x)\cdot\nu(y))\nu(y) + Z(x)_{\tan}$ along the unit tangent $\tau$ of $\Gamma$, multiplying by $H(y)$, integrating over $\Gamma$ (integrating $\nabla^\Gamma_\tau Z_{\tan} \cdot H$ by parts into $-Z_{\tan} \cdot \nabla^\Gamma H$), averaging over $t \in (0, h)$, and applying (4.7) and (4.9) yields
$$\int_\Gamma H^2\,ds \le C\,\mathcal{D}(u), \qquad \text{hence } \mathcal{K} = \int_\Gamma (H^2 + |\nabla^\Gamma H|^2)\,ds \le C\,\mathcal{D}(u). \tag{4.10}$$

*Step 5: Bounding the thick-ball net $\mathcal{Q}$ in $E^c$ via $\mathcal{W}_-(u)$.* For any $R \ge b + C_0$ (with $C_0 > 0$ chosen below) and any ball $B_R(\bar{z}) \subset E^c$, the function $h_+(x) := 1 + v(x) \ge 0$ solves $(-\Delta + 1) h_+ = 0$ in $B_R(\bar{z})$ with $h_+ \le 2$ on $\partial B_R(\bar{z})$. By the radial comparison principle against $2 I_0(|x - \bar{z}|)/I_0(R)$ and interior gradient bounds on $B_{R/2}(\bar{z})$,
$$0 \le 1 + v(x) \le C e^{-R/2}, \qquad |b(x)| \le C e^{-R/2} \qquad \forall x \in B_{R/2}(\bar{z}).$$
Since $\mathcal{C}_-(|b|) \ge \delta_- = (1+c)\operatorname{sech}(b/2) \ge e^{-b/2}$ and $w = v - c = -(1+c) + (1 + v)$, choosing the absolute constant $C_0$ so that $C e^{-C_0/2} \le 1/4$ yields $|\eta_-(x)| = |\mathcal{C}_-(|b(x)|) - (1 + v(x))| \ge \frac{1}{2} e^{-b/2}$ throughout $B_{R/2}(\bar{z})$. Integrating $W_- \ge \eta_-^2$ over the pairwise disjoint balls $B_{R/2}(\bar{z}_j)$ ($\bar{z}_j \in \mathcal{Q}$) gives
$$|\mathcal{Q}| \cdot \frac{\pi}{16} R^2 e^{-b} \le \mathcal{W}_-(u) \implies |\mathcal{Q}| \le C R^{-2} e^{b} \mathcal{W}_-(u) \le C R^{-2} e^{b} \mathcal{D}(u). \tag{4.11}$$

*Step 6: Total curvature bound.* Applying Lemma 4.1 to $\Omega := E^c$ (noting $\left|\int_\Gamma H_E\,ds\right| = \left|\int_\Gamma H_{E^c}\,ds\right|$) and substituting (4.10)–(4.11):
- In Case (1) ($P \ge 10$, $b \ge 2.5$), choose $R := \max\{b + C_0, e^{b/5}\}$ (so $R = e^{b/5}$ for $b \ge b_0$, and $R \le C e^{b/5}$ for all $b \ge 2.5$). Then (4.1), (4.10), and (4.11) yield
  $$\left|\int_\Gamma H\,ds\right| \le C\bigl(R^4 + R e^{b/2} + R^{-1} e^{b}\bigr)\mathcal{D}(u) \le C e^{4b/5} \mathcal{D}(u).$$
  Multiplying by $f_+(A) - f_-(A) \le b^2 e^{-b}$ (from (2.5)) gives
  $$\bigl(f_+(A) - f_-(A)\bigr) A^2 \left|\int_\Gamma H\,ds\right| \le C b^2 e^{-b/5} \mathcal{D}(u). \tag{4.12}$$
- In Case (2) ($P \in [\mu_0, P_1]$), choose $R := P_1 + C_0$ (fixed constant). Then (4.1), (4.10), (4.11), and (2.8) give
  $$\bigl(f_+(A) - f_-(A)\bigr) A^2 \left|\int_\Gamma H\,ds\right| \le C(\mu_0, P_1)\, |m|\, \mathcal{D}(u). \tag{4.13}$$

*Step 7: Flux discrepancy.* Let $g(r) := f_+(r) - f_-(r)$, fix a smooth cutoff $\zeta \in C^\infty(\mathbb{R}; [0, 1])$ with $\zeta(s) = 0$ for $s \le 1/4$ and $\zeta(s) = 1$ for $s \ge 1/2$, and set $\widetilde{g}(r) := \zeta(r/A) g(r)$ in Case (1) (and $\widetilde{g} := g$ directly in Case (2)). Set $B_0(x) := A\nu(y)$ and $B_1(x) := B_0(x) + \varphi(t) Z(x)$ on $U_h$, where $\varphi \in C^\infty(\mathbb{R}; [0, 1])$ satisfies $\varphi(0) = 1$, $\varphi = 0$ on $[h/2, \infty)$, and $|\varphi'| \le 4/h$. Since $Z = b - A\nu$ on $\Gamma$, $B_1 = b$ on $\Gamma$ and $B_1 = B_0$ near $t = h$. Setting $Y[B] := (\diver B) B - (DB) B$, we have $Y[B_1]\cdot\nu = Y\cdot\nu$ and $Y[B_0]\cdot\nu = A^2 H$ on $\Gamma$. By the divergence theorem on $U_h$ (exactly as in Step 7 of Reggiani, Proposition 5.4),
$$\int_\Gamma \widetilde{g}(|b|) Y \cdot \nu\,ds - g(A) A^2 \int_\Gamma H\,ds = -\int_{U_h} \Bigl(\diver\bigl(\widetilde{g}(|B_1|) Y[B_1]\bigr) - \diver\bigl(\widetilde{g}(|B_0|) Y[B_0]\bigr)\Bigr)\,dx.$$
Let $\Lambda_{\widetilde{g}} := \|\widetilde{g}\|_{W^{1,\infty}([0, 2A+K])} + \|\widetilde{g}'(r)/r\|_{W^{1,\infty}([0, 2A+K])}$. By (2.9) we have $\Lambda_{\widetilde{g}} \le C b^2 e^{-b}$ in Case (1), and by (2.8) we have $\Lambda_{\widetilde{g}} \le C(\mu_0, P_1)|m|$ in Case (2). Since $\diver(\widetilde{g}(|B|) Y[B])$ is quadratic in $DB$ with coefficients $\widetilde{g}(|B|)$ and $(\widetilde{g}'(|B|)/|B|) B_i B_j$, we have
$$\Bigl|\diver\bigl(\widetilde{g}(|B_1|) Y[B_1]\bigr) - \diver\bigl(\widetilde{g}(|B_0|) Y[B_0]\bigr)\Bigr| \le C \Lambda_{\widetilde{g}} \Bigl(\bigl(|DB_0| + |D(\varphi Z)|\bigr)|D(\varphi Z)| + |DB_0|^2\Bigr).$$
By (4.9)–(4.10), $\int_{U_h} (|DB_0|^2 + |D(\varphi Z)|^2)\,dx \le C \mathcal{D}(u)$, whence
$$\left|\int_\Gamma \widetilde{g}(|b|) Y \cdot \nu\,ds - g(A) A^2 \int_\Gamma H\,ds\right| \le C \Lambda_{\widetilde{g}}\, \mathcal{D}(u).$$
In Case (1), the cutoff remainder vanishes on $\{|b| \ge A/2\} \supset \Gamma'$, while on $\{|b| < A/2\} \subset \Gamma \setminus \Gamma'$ Lemma 2.1(4) gives $|g(|b|) - \widetilde{g}(|b|)|\,|Y \cdot \nu| \le C K |b|\,|g(|b|)| \le C K \delta_- \le C e^{-b/2}$, so integrating over $\Gamma \setminus \Gamma'$ using (4.9) adds at most $C e^{-b/2} \mathcal{D}(u)$. Combining with (4.12) and (4.13) proves (4.3) and (4.4).

*Case (3): Weak screening ($P = \mu \in (0, \mu_0]$).* Rescale by $P = \mu$ to unit period ($\tilde{b} = \mu^{-1} b$, $\tilde{A} = \mu^{-1} A$, $\tilde{J}_\mu = \mu^{-3} J_1(\mu)$, $\tilde{f}_\sigma(r) = \mu^{-2} f_\sigma(\mu r)$). Multiplying (2.13) by $\mu^{-4}$ leaves the ratio $|\mathcal{F}| / \mathcal{D}$ invariant. By Proposition 3.2, every global minimizer on $T_\Lambda^2$ ($\Lambda \ge \Lambda_*$) satisfies uniform bounds on $\rho, K$, and global inradius $R$ (so $|\mathcal{Q}| = 0$ in Lemma 4.1!). Repeating Steps 1–7 verbatim in rescaled variables (where $\tilde{\mathcal{C}}_-(r) \in [c_0, 2]$, $\tilde{A}, \tilde{J}_\mu \in [c_0, C_0]$, all weights in $\tilde{W}_-$ on $[\frac{3}{4}\tilde{A}, \frac{5}{4}\tilde{A}]$ are uniformly bounded below by an absolute constant, and $\Lambda_{\tilde{g}} \le C |m|$ by (2.8)) yields (4.5). $\square$

---

## Section 5: Proof of Theorem Y and the Main Theorem

*Proof of Theorem Y.* By symmetry $u \mapsto -u$ it suffices to consider $m \in [0, m_\star]$. Fix $\mu_0 \in (0, 1]$ from Proposition 3.2. First choose $P_1 \ge 10$ large enough that for every $P \ge P_1$ and $m \in [0, 1/2]$ (hence $b = \frac{1-m}{2} P \ge P_1/4$), the deep-screened bound (4.3) satisfies
$$C_{\mathrm{deep}}\, b^2 e^{-b/5} \le \frac{1}{2}.$$
Next, with $P_1$ now fixed as an absolute constant, set
$$m_\star := \min\left\{\frac{1}{2},\ \frac{1}{2 C_{\mathrm{mid}}(\mu_0, P_1)},\ \frac{1}{2 C_{\mathrm{weak}}}\right\} \in (0, 1/2].$$
Fix any $P > 0$, any $m \in [0, m_\star]$, and consider first any torus size $L \ge L_*(P)$ (where $L_*(P) = P\Lambda_*$ for $P \le \mu_0$ and $L_*(P) = \max\{L_0, 2P\}$ for $P > \mu_0$). Let $u_{\min} \in \mathcal{A}^m(T_L^2)$ be a global minimizer of $E_{1, J_1(P)}^m$. By Propositions 3.2 and 3.3, $\partial\{u_{\min} = 1\}$ is of class $C^{3,\alpha}$, so Proposition 2.2 and Proposition 4.2 apply, yielding $|\mathcal{F}(u_{\min})| \le \frac{1}{2}\mathcal{D}(u_{\min})$ in all three regimes $P \in (0, \mu_0]$, $P \in [\mu_0, P_1]$, and $P \in [P_1, \infty)$. Therefore,
$$L^2 \Bigl(E_{1, J_1(P)}^m(u_{\min}) - S_{1, J_1(P)}(m)\Bigr) = \mathcal{D}(u_{\min}) + \mathcal{F}(u_{\min}) \ge \frac{1}{2}\mathcal{D}(u_{\min}) \ge 0. \tag{5.1}$$
Consequently, every $u \in \mathcal{A}^m(T_L^2)$ satisfies $E_{1, J_1(P)}^m(u) \ge E_{1, J_1(P)}^m(u_{\min}) \ge S_{1, J_1(P)}(m)$. If equality holds for some $u \in \mathcal{A}^m(T_L^2)$, then $u$ is itself a global minimizer on $T_L^2$, so (5.1) forces $\mathcal{D}(u) = 0$, and Lemma 2.3 implies that $u$ is an optimal biased stripe of period $P$ compatible with $T_L^2$.

Finally, let $0 < L < L_*(P)$ and $u \in \mathcal{A}^m(T_L^2)$. Choose $N \in \mathbb{N}$ such that $N L \ge L_*(P)$, and let $\check{u} \in \mathcal{A}^m(T_{NL}^2)$ be the $L$-periodic extension of $u$ to $T_{NL}^2$. Then $E_{1, J_1(P)}^m(u; T_L^2) = E_{1, J_1(P)}^m(\check{u}; T_{NL}^2) \ge S_{1, J_1(P)}(m)$. If equality holds, then $\check{u}$ attains the lower bound on $T_{NL}^2$, hence is an optimal biased stripe of period $P$, and its $L$-periodicity forces $L e / P \in \mathbb{Z}^2 \setminus \{0\}$. This proves Theorem Y. $\square$

*Proof of the Main Theorem.* Fix $J > 0$, $L > 0$, $m \in [-m_\star, m_\star]$ (with $m_\star$ from Theorem Y), and $u \in \mathcal{A}^m(T_L^2)$. Let $P = P_J(m) > 0$ be the unique solution of (1.8). By (1.1), (1.8), rescaling $x \mapsto \lambda x$, and Theorem Y applied for every $\lambda > 0$:
$$\mathcal{E}_J(u) = \int_0^\infty E_{\lambda, J_\lambda(P)}^m(u; T_L^2)\,d\mu(\lambda) \ge \int_0^\infty S_{\lambda, J_\lambda(P)}(m)\,d\mu(\lambda) = S_J(m).$$
If equality holds, then since $d\mu(\lambda) > 0$ for $\lambda \notin 2\pi\mathbb{Z}$, we have $E_{\lambda, J_\lambda(P)}^m(u; T_L^2) = S_{\lambda, J_\lambda(P)}(m)$ for almost every $\lambda > 0$. Picking any single such $\lambda > 0$ and applying the equality characterization of Theorem Y to $\tilde{u}(y) = u(y/\lambda)$ yields that $u$ is an optimal biased stripe of period $P_J(m)$ compatible with $T_L^2$. Conversely, every compatible optimal biased stripe of period $P_J(m)$ attains $\mathcal{E}_J(u) = S_J(m)$. $\square$

---

## Section 6: Verification and Sources

All key algebraic identities, closed-form calibration formulas, universal inequalities, uniform positivity bounds across Regimes A and B, 2D calibration identities (both radial Bessel disk-in-disk configurations and non-radial 2D fields with $\zeta, \kappa, \eta \ne 0$), screened Neumann Green-function trace bounds, and Lipschitz/exponential-decay estimates for $f_+ - f_-$ are independently verified in `verify_all.py` (with full output recorded in `verification_output.txt`).

### Sources Used
- Problem statement and proposer's partial results: https://github.com/OpenRSI-Foundation/physics-commons/issues/10108 and https://github.com/DelicateNorman/polar-stripes/tree/33f152968deb0485c32a9ee0dfe8b301bf992af2 (`README.md`, `proof.md`, `disks.py`, `spectra.py`).
- D. Reggiani, *Global minimality of lamellae for isotropic Ohta–Kawasaki and Yukawa energies*, https://arxiv.org/abs/2610.08485v2.
- D. Reggiani, *A calibration approach to lamellar minimizers of the Ohta–Kawasaki and Yukawa energies*, https://arxiv.org/abs/2612.39434v1.
