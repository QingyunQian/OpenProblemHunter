# Infrared-Finite Half-Space Positivity Bounds on Photon–Graviton EFT Couplings and Charged-Black-Hole Extremality

**Problem**: `PC-002370` — *Infrared-finite half-space positivity bounds on photon-graviton EFT couplings and charged-black-hole extremality*  
**Contributor**: Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))  
**Verifier**: [`verify_all.py`](verify_all.py) (pure Python stdlib, `python3 -IS verify_all.py`, 160-bit dyadic interval arithmetic + exact rational Bernstein certificates); full verbatim transcript in [`verification_output.txt`](verification_output.txt).

---

## Executive Summary & Main Theorem

We construct an explicit, crossing-compatible, infrared-finite twice-subtracted dispersion functional for polarized $2 \to 2$ light-by-light scattering on the gapped reflecting Dirichlet–Dirichlet (DD) strip $y \in [0, Y_0]$ (the $R \to 0$ limit of Dong's $\mathrm{AdS}_4$–flat–$\mathrm{AdS}_4$ glued geometry, `arXiv:2610.19149v2`), establish unconditional positive semidefiniteness on both physical cuts ($s_\parallel \ge \Lambda_{\mathrm{EFT}}^2$ and $u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$) for **all** wall angular momenta $\ell \in \mathbb{Z}$ and all strip widths $Y_0\Lambda_{\mathrm{EFT}} \ge 9.82$, and compute certified finite geometry-dependent gravitational allowances for all three charged-black-hole weak-gravity-conjecture (WGC) combinations of the parity-even four-dimensional Einstein–Maxwell EFT:
$$\mathcal{L} = \sqrt{-g}\left(\frac{M_{\mathrm{Pl}}^2}{2}R - \frac{1}{4}F_{ab}F^{ab} + \alpha_1(F_{ab}F^{ab})^2 + \alpha_2(F_{ab}\tilde{F}^{ab})^2 + \beta W_{abcd}F^{ab}F^{cd}\right), \qquad M_{\mathrm{Pl}}^2 = (8\pi G_N)^{-1}, \tag{1}$$
in mostly-plus signature $(-,+,+,+)$.

### Three Key Structural Findings

1. **Exact Neumann Decoupling & Nonlocal Weyl Operator on the DD Strip (§2)**: Under the Dirichlet/Neumann graviton decomposition $\mathcal{P} = \mathcal{P}_D + \mathcal{P}_N$ (`arXiv:2610.19149v2`, Eq. 4.15), the entire Neumann graviton sector—including the infrared-divergent massless zero mode $n=0$ with propagator $1/(q^2 Y_0)$—decouples identically at $O(s_\parallel^2)$ from all photon polarization channels (`TE+TE`, `TM+TM`, `TM+TE`) for both minimal gravity and $\beta WFF$. Simultaneously, integrating $\partial_y^2 G_{\mathrm{DD}}$ by parts against the Dirichlet graviton modes reveals that the leading $O(s_\parallel^2)$ $\beta WFF$ contribution is **nonlocal** on the strip:
   $$\mathcal{M}_\beta^{\mathrm{TE+TE}}(s_\parallel,-q^2) = +4\frac{\beta}{M_{\mathrm{Pl}}^2}s_\parallel^2\Big(2q^2\langle\rho_{\mathrm{TE}}, G_{\mathrm{DD}}(q)\rho_{\mathrm{TE}}\rangle - \langle\rho_{\mathrm{TE}}, \rho_{\mathrm{TE}}\rangle\Big), \tag{2}$$
   with the opposite sign for `TM+TM` and identically zero for `TM+TE`. Its effective coupling ratio $\eta_\beta(q) = \frac{2q^2\langle\rho, G_{\mathrm{DD}}(q)\rho\rangle - \langle\rho,\rho\rangle}{\langle\rho,\rho\rangle} \in (-1, +1)$ interpolates from $-1$ (deep strip regime $q \ll k_1 = \pi/Y_0$) to $+1$ (flat-space limit $q \gg k_1$).

2. **1D-Marginal Bochner Obstruction on $\mathbb{R}^d$ ($d \ge 3$) & Exact $\mathbb{R}^2$-PSD Bessel Breakthrough (§4)**: By Bochner's theorem, *any* radial PSD kernel on $\mathbb{R}^d$ with $d \ge 3$ (including Dong's $\mathbb{R}^4$ cubic kernel $(1-r/q_{\max})_+^3$) has a monotonically non-increasing 1D marginal, forcing $\bar{\eta}_\beta > -1$ strictly and preventing exact isolation of the electric/magnetic WGC combination $4\alpha_1 \mp \beta/M_{\mathrm{Pl}}^2$. Restricting to the single-mode equal-mass $\mathbb{R}^2$ sector ($d \equiv 0$, $r = q$) unlocks the $\mathbb{R}^2$-PSD Bessel modulation $J_0(\alpha q) = \sum_{\ell\in\mathbb{Z}} [J_\ell(\alpha P)]^2 e^{i\ell\theta}$ (Jacobi–Anger/Graf addition), whose negative lobes achieve **exact $\bar{\eta}_\beta = -1$** (zero gap on $\beta/M_{\mathrm{Pl}}^2$) and $\langle q^2 \rangle < 0$ simultaneously. Combining the electric conducting strip (`E-wall`) with exact bulk electromagnetic duality $F \mapsto \tilde{F}$ on the dual magnetic conducting strip (`M-wall`, which swaps `TE` $\leftrightarrow$ `TM` and flips $\beta \mapsto -\beta$ while keeping $\alpha_1, \alpha_2, M_{\mathrm{Pl}}$ and all Dirichlet graviton modes invariant) yields identical bounds $c_{\mathrm{mag}} = c_{\mathrm{elec}}$ with $O((Y_0\Lambda_{\mathrm{EFT}})^{-5})$ wall-layer suppression.

3. **Meromorphic Standing-Wave Polarizations & Kronecker-Factorized All-$\ell$, All-$s_\parallel$ PSD Proof (§3, §5)**: We construct explicit single-valued meromorphic standing-wave polarizations $\{A_{\eta,i}, A_{\zeta,i}\}$ satisfying exact strip boundary conditions, exact Lorenz gauge $\partial_\mu A^\mu = 0$, zero branch cuts, pole confinement $|s_{\mathrm{pole}}| \le 0.74622\,\Lambda_{\mathrm{EFT}}^2 < \Lambda_{\mathrm{EFT}}^2$, and exact $+1$ crossing under $1 \leftrightarrow 3$ ($s_\parallel \leftrightarrow u_\parallel$). Adding a crossing-symmetric $O(s_\parallel^{-2})$ regularization $\tilde{\kappa}_1 \frac{m^2 q_{\max}^2}{-(s_\parallel-q^2)(u_\parallel-q^2)}\mathbf{A}$ (with $\tilde{\kappa}_1 = \kappa_1/2 = 4$, which contributes **identically zero** to all 4-derivative and 6-derivative EFT couplings!) factorizes the full $4 \times 4$ equal-mass kernel on $S^1$ into three independently PSD factors:
   $$\mathbf{K}_{\mathrm{full}}(\theta) = \frac{J_0(\alpha q(\theta))}{s_\parallel - 4m^2}\,\Big[K_{A0}(\theta)\,\mathbf{M}_{\mathrm{reg}}(\theta)\Big] \otimes \Big[K_B(\theta)\,\mathbf{M}_{\mathrm{reg}}(\theta)\Big]. \tag{3}$$
   By the discrete convolution / Schur product theorem on $S^1$, positivity for **all** $\ell \in \mathbb{Z}$, **all** $s_\parallel, u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$, **all** $Y_0\Lambda_{\mathrm{EFT}} \ge 9.82$, and **all** $\alpha \ge 0$ reduces to a 2D determinant inequality independent of $\alpha$, proved analytically for $x = \ell\theta_{\max} \ge X_0$ via 3-step integration by parts and certified on $[0, X_0] \times [0,1] \times [0,0.32]$ in 160-bit interval arithmetic.

### Certified Master Bounds Theorem

Set $\Lambda \equiv \Lambda_{\mathrm{EFT}}$, $q_{\max} = \Lambda/\sqrt{2}$, and let $\epsilon_{\mathrm{wall}}$ denote the fraction of the local contact matrix element supported inside the two wall boundary layers $[0, \Lambda^{-1}] \cup [Y_0-\Lambda^{-1}, Y_0]$ (which controls short-distance boundary matching error as in Dong `arXiv:2610.19149v2` §5.4). Under the standard assumptions of weakly coupled Einstein–Maxwell EFT below $\Lambda_{\mathrm{EFT}}$, Hermitian analyticity, crossing symmetry, and twice-subtracted Regge boundedness on the gapped DD strip, every UV completion satisfies the following infrared-finite inequalities (all intervals rigorously certified in 160-bit dyadic arithmetic by [`verify_all.py`](verify_all.py)):

1. **Electric & Magnetic WGC Inequalities (Unconditional All-$\ell$, All-$s_\parallel \ge \Lambda^2$ Proof; Single-Mode $n=1$ Bessel-Modulated Family $\mathcal{F}_{\mathrm{EM}}(\epsilon_{\mathrm{wall}})$)**:
   $$\Lambda^4\left(4\alpha_1 - \frac{\beta}{M_{\mathrm{Pl}}^2}\right) + c_{\beta^2}\,\Lambda^4\,\frac{\Lambda^2\beta^2}{M_{\mathrm{Pl}}^2} \ge -c_{\mathrm{elec}}\,\frac{\Lambda^2}{M_{\mathrm{Pl}}^2} \quad (\text{E-wall, }\mathrm{TE}_1+\mathrm{TE}_1), \tag{4a}$$
   $$\Lambda^4\left(4\alpha_1 + \frac{\beta}{M_{\mathrm{Pl}}^2}\right) + c_{\beta^2}\,\Lambda^4\,\frac{\Lambda^2\beta^2}{M_{\mathrm{Pl}}^2} \ge -c_{\mathrm{mag}}\,\frac{\Lambda^2}{M_{\mathrm{Pl}}^2} \quad (\text{M-wall, }\mathrm{TM}_1+\mathrm{TM}_1), \tag{4b}$$
   with $c_{\mathrm{mag}} = c_{\mathrm{elec}}$ exactly by bulk EM duality, exact $\bar{\eta}_\beta = -1$, and $\langle q^2 \rangle < 0$:

   | Wall Tolerance $\epsilon_{\mathrm{wall}}$ | Strip Width $Y_0\Lambda$ | Certified Wall Frac (ub) | Optimal Bessel Bracket $[\alpha_- q_{\max}, \alpha_+ q_{\max}]$ | Certified $c_{\mathrm{elec}} = c_{\mathrm{mag}}$ | Certified $c_{\beta^2}$ | $\langle q^2\rangle/\Lambda^2$ (ub) |
   | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
   | $\le 10^{-3}$ | $10.0$ | $9.91 \times 10^{-4}$ | $[9.35, 9.60]$ | $[2.44276,\; \mathbf{2.44566}]$ | $[+0.32279, +0.32314]$ | $-2.51 \times 10^{-3}$ |
   | $\le 10^{-4}$ | $16.0$ | $9.73 \times 10^{-5}$ | $[11.10, 11.35]$ | $[6.25169,\; \mathbf{6.26096}]$ | $[+0.12208, +0.12234]$ | $-2.64 \times 10^{-3}$ |
   | $\le 10^{-5}$ | $25.3$ | $9.95 \times 10^{-6}$ | $[14.05, 14.35]$ | $[15.62612,\; \mathbf{15.65346}]$ | $[+0.04704, +0.04718]$ | $-1.80 \times 10^{-3}$ |
   | **$\le 10^{-6}$ (Primary)** | **$40.1$** | **$9.99 \times 10^{-7}$** | **$[18.80, 19.10]$** | **$[39.23782,\; \mathbf{39.32029}]$** | **$[+0.01756, +0.01765]$** | **$-1.20 \times 10^{-3}$** |
   | $\le 10^{-7}$ | $63.6$ | $9.97 \times 10^{-8}$ | $[26.20, 26.80]$ | $[98.64651,\; \mathbf{98.89765}]$ | $[+0.00655, +0.00661]$ | $-6.50 \times 10^{-4}$ |
   | $\le 10^{-8}$ | $100.8$ | $9.98 \times 10^{-9}$ | $[38.00, 38.80]$ | $[247.64812,\; \mathbf{248.43592}]$ | $[+0.00244, +0.00250]$ | $-3.19 \times 10^{-4}$ |

   At the primary $\epsilon_{\mathrm{wall}} \le 10^{-6}$ benchmark ($Y_0\Lambda = 40.1$), $c_{\beta^2} \le 0.01766$ is three orders of magnitude smaller than $c_{\mathrm{elec}} \le 39.321$ (vanishing as $O((Y_0\Lambda)^{-2})$), and in weakly coupled EFTs obeying photon–graviton causality ($|\Lambda^2 \beta| \lesssim O(1)$), the $\beta^2$ term shifts the allowance by $\lesssim 0.02$.

2. **Dyonic WGC Inequality ($\alpha_2$, `TM+TE` on `E-wall`, $\beta$-Independent)**:
   $$\Lambda^4\,\alpha_2 \ge -c_{\mathrm{dyon}}\,\frac{\Lambda^2}{M_{\mathrm{Pl}}^2} - c_{\beta^2}^{\mathrm{dyon}}\,\Lambda^4\,\frac{\Lambda^2\beta^2}{M_{\mathrm{Pl}}^2}, \tag{5}$$
   where for all $\epsilon_{\mathrm{wall}} \le 10^{-4}$ we certify **$c_{\beta^2}^{\mathrm{dyon}} < 0$ (strictly favorable sign)**, so $-c_{\beta^2}^{\mathrm{dyon}} \Lambda^6 \beta^2 / M_{\mathrm{Pl}}^2 \ge 0$ drops out unconditionally and $\Lambda^4 \alpha_2 \ge -c_{\mathrm{dyon}}\,\Lambda^2/M_{\mathrm{Pl}}^2$ holds with **zero** assumption on $|\beta|$:

   | Family & PSD Scope | $\epsilon_{\mathrm{wall}}$ | $Y_0\Lambda$ | Wall Frac (ub) | Pole Clear. (ub) | Certified $c_{\mathrm{dyon}}$ | Certified $c_{\beta^2}^{\mathrm{dyon}}$ |
   | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
   | Single-mode $\mathrm{TM}_1\times\mathrm{TE}_1$ (**unconditional all-$\ell$, all-$s_\parallel$**) | $\le 10^{-3}$ | $38.0$ | $9.54 \times 10^{-4}$ | $0$ (exact) | $[6.18562,\; \mathbf{6.18917}]$ | $[-0.00009, +0.00031]$ |
   | Single-mode $\mathrm{TM}_1\times\mathrm{TE}_1$ (**unconditional all-$\ell$, all-$s_\parallel$**) | $\le 10^{-4}$ | $81.0$ | $9.89 \times 10^{-5}$ | $0$ (exact) | $[16.75873,\; \mathbf{16.76652}]$ | $[-0.00565, -0.00554] < 0$ |
   | Single-mode $\mathrm{TM}_1\times\mathrm{TE}_1$ (**unconditional all-$\ell$, all-$s_\parallel$**) | $\le 10^{-5}$ | $174.0$ | $9.99 \times 10^{-6}$ | $0$ (exact) | $[41.59741,\; \mathbf{41.61361}]$ | $[-0.00619, -0.00614] < 0$ |
   | Single-mode $\mathrm{TM}_1\times\mathrm{TE}_1$ (**unconditional all-$\ell$, all-$s_\parallel$**) | $\le 10^{-6}$ | $375.0$ | $9.98 \times 10^{-7}$ | $0$ (exact) | $[97.41955,\; \mathbf{97.45348}]$ | $[-0.00607, -0.00604] < 0$ |
   | **2-mode $\mathrm{TM}\{0,2\}\times\mathrm{TE}\{1,3\}$** (even TM, Cholesky $16\times 16$ grid) | **$\le 10^{-6}$** | **$44.5$** | **$9.28 \times 10^{-7}$** | **$0.179 < 1$** | **$[4.24638,\; \mathbf{4.25165}]$** | **$\le -0.00643 < 0$** |
   | **2-mode $\mathrm{TM}\{1,3\}\times\mathrm{TE}\{1,3\}$** (strictly gapped, Cholesky $16\times 16$ grid) | **$\le 10^{-6}$** | **$58.0$** | **$9.32 \times 10^{-7}$** | **$0.188 < 1$** | **$[8.56444,\; \mathbf{8.57467}]$** | **$\le -0.00696 < 0$** |

3. **Pure $F^4$ Bound on $\alpha_1$ (via `E-wall` + `M-wall` Average, $\beta$ Cancels Identically)**:
   - Unconditional all-$\ell$, all-$s_\parallel$ single-mode $n=1$ ($\alpha=0$, $Y_0\Lambda = 40.1$, $\epsilon_{\mathrm{wall}} \le 9.99 \times 10^{-7}$):
     $$\Lambda^4\alpha_1 \ge -c_{\alpha_1}\,\frac{\Lambda^2}{M_{\mathrm{Pl}}^2}, \qquad c_{\alpha_1} \in [4.70833,\; \mathbf{4.74473}] \quad (4\alpha_1 \ge -18.9789\,\Lambda^{-2} M_{\mathrm{Pl}}^{-2}).$$
   - 2-mode $\mathrm{TE}\{1,3\}$ (`sin^3` profile $c = [3, -1]$, $Y_0\Lambda = 28.5$, $\epsilon_{\mathrm{wall}} \le 9.36 \times 10^{-7}$, pole clearance $0.778 < 1$):
     $$c_{\alpha_1} \in [2.18654,\; \mathbf{2.20491}] \quad (4\alpha_1 \ge -8.8196\,\Lambda^{-2} M_{\mathrm{Pl}}^{-2}).$$

---

## §1. Four-Dimensional Einstein–Maxwell EFT & Charged Black Hole Extremality

### 1.1 Conventions and Black-Hole Extremality Shift

We work in four-dimensional mostly-plus metric signature $\eta_{ab} = \mathrm{diag}(-1, +1, +1, +1)$ with $\varepsilon_{0123} = +1$ ($\varepsilon^{0123} = -1$) and Hodge dual $\tilde{F}^{ab} = \frac{1}{2}\varepsilon^{abcd}F_{cd}$. Expanding the metric around Minkowski space as $g_{ab} = \eta_{ab} + \frac{2}{M_{\mathrm{Pl}}}h_{ab}$ with $M_{\mathrm{Pl}}^2 = (8\pi G_N)^{-1}$ yields the canonical de Donder graviton propagator
$$D_{ab,cd}(q) = \frac{-i\,\mathcal{P}_{ab,cd}}{q^2 - i0}, \qquad \mathcal{P}_{ab,cd} = \frac{1}{2}(\eta_{ac}\eta_{bd} + \eta_{ad}\eta_{bc} - \eta_{ab}\eta_{cd}). \tag{6}$$

As established by Kats–Motl–Padi (2006) and summarized in Henriksson–McPeak–Russo–Vichi (`arXiv:2203.08164`, Eq. 182–189), the leading four-derivative operators in Eq. (1) shift the extremal mass-to-charge ratio of a large electrically charged Reissner–Nordström black hole of charge $q$ to
$$\frac{m}{\sqrt{2}\,q\,M_{\mathrm{Pl}}} = 1 - \frac{4 M_{\mathrm{Pl}}^4}{5 q^2}\left(4\alpha_1 - \frac{\beta}{M_{\mathrm{Pl}}^2}\right) + O(\alpha_i^2, \dots). \tag{7}$$
Superextremality ($m < \sqrt{2}\,q\,M_{\mathrm{Pl}}$) for electric, magnetic, and general dyonic black holes corresponds to positivity of the three combinations
$$4\alpha_1 - \frac{\beta}{M_{\mathrm{Pl}}^2} \quad (\text{electric}), \qquad 4\alpha_1 + \frac{\beta}{M_{\mathrm{Pl}}^2} \quad (\text{magnetic}), \qquad \alpha_2 \quad (\text{dyonic}). \tag{8}$$
In full four-dimensional Minkowski space, Henriksson et al. (`arXiv:2203.08164`, Eq. 892–897) obtained for $g_2 = 8(\alpha_1 + \alpha_2)$ the infrared-divergent lower bound
$$g_2 \ge -\frac{24.257}{M^2 M_{\mathrm{Pl}}^2}\log\!\left(\frac{M}{m_{\mathrm{IR}}}\right) + \frac{33.328}{M^2 M_{\mathrm{Pl}}^2}, \tag{9}$$
where the $\log(M/m_{\mathrm{IR}})$ divergence arises directly from the massless $t$-channel graviton pole $G_N s^2 / (-t)$.

### 1.2 Exact Flat-Space $2 \to 2$ Photon Amplitudes & Bulk Electromagnetic Duality

For four all-incoming massless photons $(p_i, \epsilon_i)$ with $s = -(p_1+p_2)^2$, $t = -(p_1+p_3)^2$, $u = -(p_1+p_4)^2$ ($s+t+u=0$), direct tensor contraction of the EFT action (1) gives the linear-polarization amplitudes (verified to $< 10^{-35}$ in Stage 1 of [`verify_all.py`](verify_all.py) on exact Pythagorean kinematics):
$$\begin{aligned}
\mathcal{M}_{xx\to xx}(s,t,u) &= \frac{1}{2 M_{\mathrm{Pl}}^2}\left(\frac{s^3}{tu}+\frac{t^3}{su}+\frac{u^3}{st}\right) + \left(8\alpha_1 + \frac{2\beta}{M_{\mathrm{Pl}}^2}\right)(s^2+t^2+u^2) + 10\frac{\beta^2}{M_{\mathrm{Pl}}^2}stu, \\
\mathcal{M}_{yy\to yy}(s,t,u) &= \frac{1}{2 M_{\mathrm{Pl}}^2}\left(\frac{s^3}{tu}+\frac{t^3}{su}+\frac{u^3}{st}\right) + \left(8\alpha_1 - \frac{2\beta}{M_{\mathrm{Pl}}^2}\right)(s^2+t^2+u^2) + 10\frac{\beta^2}{M_{\mathrm{Pl}}^2}stu, \\
\mathcal{M}_{xy\to xy}(s,t,u) &= \frac{1}{2 M_{\mathrm{Pl}}^2}\left(\frac{s^3}{tu}+\frac{u^3}{st}-\frac{t^3}{su}\right) - 8\alpha_1 t^2 + 8\alpha_2(s^2+u^2) + \frac{\beta^2}{M_{\mathrm{Pl}}^2}\left(-4stu + \frac{2}{3}t^3\right).
\end{aligned} \tag{10}$$
Here $\hat{y}$ is normal to the scattering plane and $\hat{x}$ lies in the scattering plane. Expanding at fixed $t = -q^2$ as $|s| \to \infty$ gives the exact $O(s^2)$ coefficients:
- `xx -> xx`: $\frac{1}{M_{\mathrm{Pl}}^2 q^2} + 16\alpha_1 + \frac{4\beta}{M_{\mathrm{Pl}}^2} + 10 q^2 \frac{\beta^2}{M_{\mathrm{Pl}}^2}$,
- `yy -> yy`: $\frac{1}{M_{\mathrm{Pl}}^2 q^2} + 16\alpha_1 - \frac{4\beta}{M_{\mathrm{Pl}}^2} + 10 q^2 \frac{\beta^2}{M_{\mathrm{Pl}}^2}$,
- `xy -> xy`: $\frac{1}{M_{\mathrm{Pl}}^2 q^2} + 16\alpha_2 - 4 q^2 \frac{\beta^2}{M_{\mathrm{Pl}}^2}$.

Moreover, under bulk electromagnetic duality $F_{ab} \mapsto \tilde{F}_{ab}$ (for any on-shell field configuration):
$$F_{ab}F^{ab} \mapsto -F_{ab}F^{ab}, \qquad F_{ab}\tilde{F}^{ab} \mapsto +F_{ab}\tilde{F}^{ab}, \qquad W_{abcd}F^{ab}F^{cd} \mapsto -W_{abcd}F^{ab}F^{cd}. \tag{11}$$
Thus $(F_{ab}F^{ab})^2$ and $(F_{ab}\tilde{F}^{ab})^2$ are **strictly invariant** under $F \mapsto \tilde{F}$, whereas $W_{abcd}F^{ab}F^{cd}$ **strictly flips sign** (verified directly in 160-bit interval arithmetic to $8.83 \times 10^{-44}$ in Stage 1 of [`verify_all.py`](verify_all.py)). Consequently, bulk EM duality maps the theory $(\alpha_1, \alpha_2, \beta)$ to $(\alpha_1, \alpha_2, -\beta)$ while interchanging electric (`E-wall`) and magnetic (`M-wall`) conducting boundary conditions.

---

## §2. DD-Strip Geometry, Exact Neumann Decoupling, and the Nonlocal Weyl Operator

### 2.1 Reflecting DD Strip (`E-wall` and Dual `M-wall`)

Following Dong (`arXiv:2610.19149v2`, §4.1 & §5.4), we confine the four-dimensional Minkowski interaction region to the flat strip $x = (x^a, y) \in \mathbb{R}^{1,2} \times [0, Y_0]$ ($a \in \{0,1,2\}$ tangential to the walls, $y \equiv x^3$ normal) bounded at $y = 0, Y_0$ by reflecting Dirichlet walls obtained as the $R \to 0$ limit of exterior $\mathrm{AdS}_4$ regions. The background preserves exact $ISO(1,2)$ Poincaré symmetry along the walls.

For the metric fluctuation $h_{\mu\nu}$, the exact DD-strip graviton propagator decomposes orthogonally into Dirichlet ($D$) and Neumann ($N$) tensor projectors (`arXiv:2610.19149v2`, Eq. 4.15):
$$G_{\mu\nu,\rho\sigma}^{\mathrm{DD}}(q_\parallel; y, y') = \mathcal{P}^D_{\mu\nu,\rho\sigma}(q_\parallel)\,G_{\mathrm{DD}}(q; y, y') + \mathcal{P}^N_{\mu\nu,\rho\sigma}(q_\parallel)\,G_{\mathrm{NN}}(q; y, y'), \tag{12}$$
where $q = \sqrt{q_\parallel^2}$ for spacelike tangential transfer $t_\parallel = -q_\parallel^2 = -q^2$,
$$\mathcal{P}^D = \frac{1}{2}\big(\mathcal{P} - \mathcal{P}\mathcal{R}_D\big), \qquad \mathcal{P}^N = \frac{1}{2}\big(\mathcal{P} + \mathcal{P}\mathcal{R}_D\big), \qquad \mathcal{R}_D = \mathcal{R} - 2\Pi_{\mathrm{TT}}^{(3)}, \tag{13}$$
with $\mathcal{R}$ reflecting the $y$-index ($h_{ay} \mapsto -h_{ay}$, $h_{ab}, h_{yy} \mapsto +h_{ab}, +h_{yy}$) and $\Pi_{\mathrm{TT}}^{(3)}$ projecting onto the 3D wall-transverse traceless tensor built from $\pi_{ab} = \eta_{ab} - q_a q_b / q^2$. The scalar Green functions are
$$G_{\mathrm{DD}}(q; y, y') = \sum_{n=1}^{\infty} \frac{u_n(y)u_n(y')}{q^2 + k_n^2}, \qquad G_{\mathrm{NN}}(q; y, y') = \frac{1}{q^2 Y_0} + \sum_{n=1}^{\infty}\frac{v_n(y)v_n(y')}{q^2 + k_n^2}, \tag{14}$$
where $k_n = n\pi/Y_0$, $u_n(y) = \sqrt{2/Y_0}\sin(k_n y)$, and $v_n(y) = \sqrt{2/Y_0}\cos(k_n y)$ (with $v_0(y) = 1/\sqrt{Y_0}$). Crucially, $G_{\mathrm{DD}}$ has a mass gap $k_1 = \pi/Y_0 > 0$, whereas $G_{\mathrm{NN}}$ carries a gapless $n=0$ zero mode $1/(q^2 Y_0)$.

For the photon field $A_\mu$ on the strip, two dual gauge-invariant reflecting boundary conditions preserve $ISO(1,2)$ and unitarity:
- **Electric conducting walls (`E-wall`)**: $F_{ab}|_{0,Y_0} = 0$ (in Lorenz gauge: $A_a|_{0,Y_0} = 0$, $\partial_y A_y|_{0,Y_0} = 0$). The orthonormal eigenmodes split into:
  - **TE** ($n \ge 1$, mass $k_n = n\pi/Y_0$): $A_a \propto u_n(y)$, $A_y = 0$, vanishing at both walls;
  - **TM** ($n \ge 0$, mass $k_n = n\pi/Y_0$): $A_y \propto v_n(y)$, $A_a \propto u_n(y)$ (for $n=0$: purely $A_y = v_0(y) = 1/\sqrt{Y_0}$).
- **Magnetic conducting walls (`M-wall`)**: $\tilde{F}_{ab}|_{0,Y_0} = 0$, i.e. $F_{ay}|_{0,Y_0} = 0$ (dual potential $\tilde{A}_a|_{0,Y_0} = 0$, $\partial_y \tilde{A}_y|_{0,Y_0} = 0$; cf. Witten 2003 / Marolf–Ross 2006). Bulk EM duality $F \mapsto \tilde{F}$ maps `E-wall` `TE` modes identically onto `M-wall` `TM` modes (now vanishing at the walls as $u_n(y) = \sqrt{2/Y_0}\sin(k_n y)$!) and flips $\beta \mapsto -\beta$.

### 2.2 Theorem 1: Exact Decoupling of the Neumann Zero Mode & Nonlocal Weyl Formula

**Proposition 1 (Exact $O(s_\parallel^2)$ EFT Amplitude on the DD Strip).** *Let $\rho_{13}(y) = f_1(y) f_3(y)$ and $\rho_{24}(y) = g_2(y) g_4(y)$ denote the normal-mode density profiles of pairs $(1,3)$ and $(2,4)$ on `E-wall` (where $f_n = u_n$ for `TE` and $f_n = v_n$ for `TM`). Then at fixed spacelike tangential transfer $t_\parallel = -q^2$ and large $|s_\parallel|$:*
1. *(Exact Neumann Decoupling)* The entire Neumann graviton exchange $\mathcal{P}^N G_{\mathrm{NN}}$—including the massless $n=0$ mode $1/(q^2 Y_0)$—contributes **identically zero** at $O(s_\parallel^2)$ to all three polarization channels (`TE+TE`, `TM+TM`, `TM+TE`), for both minimal Einstein gravity and the $\beta WFF$ vertex.
2. *(Exact $O(s_\parallel^2)$ Coefficients)* Defining the local overlap $\langle \rho_{13}, \rho_{24}\rangle = \int_0^{Y_0}\rho_{13}(y)\rho_{24}(y)\,dy$, the Dirichlet graviton form factor $\langle\rho_{13}, G_{\mathrm{DD}}(q)\rho_{24}\rangle = \sum_{n\ge 1}\frac{P_{13}(n) P_{24}(n)}{q^2 + k_n^2}$ with $P_{ij}(n) = \int_0^{Y_0} \rho_{ij}(y) u_n(y)\,dy$, the exact $O(s_\parallel^2)$ coefficients of the strip amplitudes are:
   $$\begin{aligned}
   \left[\mathcal{M}^{\mathrm{TE+TE}}(s_\parallel, -q^2)\right]_{s_\parallel^2} &= \frac{1}{M_{\mathrm{Pl}}^2}\langle\rho_{\mathrm{TE}}, G_{\mathrm{DD}}(q)\rho_{\mathrm{TE}}\rangle + 16\alpha_1\langle\rho_{\mathrm{TE}},\rho_{\mathrm{TE}}\rangle \\
   &\quad + 4\frac{\beta}{M_{\mathrm{Pl}}^2}\Big(2q^2\langle\rho_{\mathrm{TE}}, G_{\mathrm{DD}}(q)\rho_{\mathrm{TE}}\rangle - \langle\rho_{\mathrm{TE}},\rho_{\mathrm{TE}}\rangle\Big) \\
   &\quad + \frac{\beta^2}{M_{\mathrm{Pl}}^2}\left(4\sum_{n\ge 1} P_{\mathrm{TE}}(n)^2\frac{(q^2-k_n^2)^2}{q^2+k_n^2} + 6q^2\langle\rho_{\mathrm{TE}},\rho_{\mathrm{TE}}\rangle + 6\langle\rho'_{\mathrm{TE}},\rho'_{\mathrm{TE}}\rangle\right),
   \end{aligned} \tag{15}$$
   $$\begin{aligned}
   \left[\mathcal{M}^{\mathrm{TM+TE}}(s_\parallel, -q^2)\right]_{s_\parallel^2} &= \frac{1}{M_{\mathrm{Pl}}^2}\langle\rho_{\mathrm{TM}}, G_{\mathrm{DD}}(q)\rho_{\mathrm{TE}}\rangle + 16\alpha_2\langle\rho_{\mathrm{TM}},\rho_{\mathrm{TE}}\rangle \\
   &\quad - 4\frac{\beta^2}{M_{\mathrm{Pl}}^2}\sum_{n\ge 1} P_{\mathrm{TM}}(n)P_{\mathrm{TE}}(n)\frac{(q^2-k_n^2)^2}{q^2+k_n^2}.
   \end{aligned} \tag{16}$$
   On the dual `M-wall`, $\mathcal{M}^{\mathrm{TM+TM}}_{\mathrm{M\text{-}wall}}$ is obtained from Eq. (15) by $\beta \mapsto -\beta$ with the identical vanishing normal profile $\rho_{\mathrm{TM}}^{\mathrm{M\text{-}wall}} = u_n(y)^2$.

*Proof sketch & direct verification*: At $O(s_\parallel^2)$, the leading minimal stress-tensor vertex for any tangential null pair $(p_{1\parallel}, p_{3\parallel})$ with $p_{1\parallel} \cdot q_\parallel = O(1)$ is purely tangential and null: $V_{\min,13}^{ab} \sim 2 p_{1\parallel}^a p_{1\parallel}^b\,\rho_{13}(y)$. Because $p_{1\parallel}^a p_{1\parallel}^b$ is a 3D wall-transverse traceless symmetric tensor ($q_a p_{1\parallel}^a = 0$, $\eta_{ab} p_{1\parallel}^a p_{1\parallel}^b = 0$), it satisfies $\mathcal{R}_D(p_1 p_1) = -(p_1 p_1)$, so $\mathcal{P}^N(p_1 p_1) = 0$ identically while $(p_1 p_1)\mathcal{P}^D(p_2 p_2) = (p_1\cdot p_2)^2 = s_\parallel^2/4$. For the Weyl vertex $V_\beta$ at $O(s_\parallel)$, contracting the linearized Weyl tensor $W_{abcd}[q_\parallel, \partial_y]$ with $F_1^{ab}F_3^{cd}$ produces the exact differential operator $(q^2 - \partial_y^2) h_{\mathrm{TT}}$ for `TE+TE` (and $-(q^2 - \partial_y^2) h_{\mathrm{TT}}$ for `TM+TM`, zero for `TM+TE`). Acting on each Dirichlet graviton eigenmode $u_n(y)$ (which satisfies $-\partial_y^2 u_n = +k_n^2 u_n$), the numerator becomes $(q^2 - k_n^2)$ while the propagator is $(q^2 + k_n^2)^{-1}$. Applying the algebraic identity
$$\frac{q^2 - k_n^2}{q^2 + k_n^2} = \frac{2q^2}{q^2 + k_n^2} - 1 \tag{17}$$
and Parseval's identity $\sum_{n\ge 1} P_{13}(n) P_{24}(n) = \langle\rho_{13},\rho_{24}\rangle$ immediately produces Eq. (15). For double-Weyl exchange ($\beta^2/M_{\mathrm{Pl}}^2$), the $t$-channel contributes $+4\sum_n P(n)^2 \frac{(q^2-k_n^2)^2}{q^2+k_n^2}$ in `TE+TE` (and $-4\sum_n P_{\mathrm{TM}}(n) P_{\mathrm{TE}}(n)\frac{(q^2-k_n^2)^2}{q^2+k_n^2}$ in `TM+TE`), while the $s$- and $u$-channel exchanges contribute $+6(q^2\langle\rho,\rho\rangle + \langle\rho',\rho'\rangle)$ in `TE+TE` (matching $+6 q^2$ in flat space, where $4+6=10$ in Eq. 10) and identically zero in `TM+TE` (matching flat space `xy->xy`, where $s=u=0$ and $t=-4q^2$). All three identities—algebraic TT decoupling (`0.00e+00`), zero-mode decoupling (`~1e-13`), nonlocal Weyl formula, and double-Weyl formula—are independently verified by first-principles 4D mode summation in Stage 2 of [`verify_all.py`](verify_all.py). $\square$

### 2.3 Why Flat-Space Intuition Fails for $WFF$: The Effective Ratio $\eta_\beta(q)$

Define the dimensionless Weyl-to-contact ratio for a symmetric single-mode profile $\rho(y) = u_1(y)^2 = \frac{2}{Y_0}\sin^2(\pi y/Y_0)$:
$$\eta_\beta(q) := \frac{2q^2\langle\rho, G_{\mathrm{DD}}(q)\rho\rangle - \langle\rho,\rho\rangle}{\langle\rho,\rho\rangle} \in (-1, +1). \tag{18}$$
For `TE+TE`, Eq. (15) reads (dropping $O(\beta^2)$ for display):
$$\left[\mathcal{M}^{\mathrm{TE+TE}}\right]_{s_\parallel^2} = 4\langle\rho,\rho\rangle\left(4\alpha_1 + \eta_\beta(q)\,\frac{\beta}{M_{\mathrm{Pl}}^2}\right) + \frac{1}{M_{\mathrm{Pl}}^2}\langle\rho, G_{\mathrm{DD}}(q)\rho\rangle. \tag{19}$$
Observe the dramatic sign flip in $\eta_\beta(q)$:
- As $q \to \infty$ (flat-space limit, $q \gg k_1$), $q^2 G_{\mathrm{DD}}(q) \to \mathbf{1}$, so $\eta_\beta(q) \to +1$ (matching flat-space `xx -> xx`, which probes $4\alpha_1 + \beta/M_{\mathrm{Pl}}^2$).
- As $q \to 0$ (strip-regulated IR limit, $q \ll k_1$), $q^2 G_{\mathrm{DD}}(q) \to 0$, so $\eta_\beta(q) \to -1$ (matching the electric WGC combination $4\alpha_1 - \beta/M_{\mathrm{Pl}}^2$)!

Thus, to isolate the **exact** electric WGC combination $4\alpha_1 - \beta/M_{\mathrm{Pl}}^2$ on `E-wall` (`TE+TE`)—and by EM duality the exact magnetic WGC combination $4\alpha_1 + \beta/M_{\mathrm{Pl}}^2$ on `M-wall` (`TM+TM`)—a transfer smearing weight $w(q)$ must satisfy the **exact Weyl-matching condition**:
$$\bar{\eta}_\beta[w] := \frac{\int_0^{q_{\max}} w(q)\,\eta_\beta(q)\,dq}{\int_0^{q_{\max}} w(q)\,dq} = -1 \quad \Longleftrightarrow \quad \int_0^{q_{\max}} w(q)\,q^2\,\langle\rho, G_{\mathrm{DD}}(q)\rho\rangle\,dq = 0. \tag{20}$$
Because $q^2\langle\rho, G_{\mathrm{DD}}(q)\rho\rangle > 0$ for all $q > 0$, **any strictly nonnegative weight $w(q) \ge 0$ strictly fails Eq. (20)** ($\bar{\eta}_\beta > -1$)! A weight $w(q)$ that is PSD on physical cuts yet oscillates negatively in $q$ is therefore essential.

---

## §3. Meromorphic Crossing-Covariant Standing-Wave Polarizations

To deform the fixed-$t_\parallel$ energy contour in the complex $s_\parallel$-plane without encountering square-root branch cuts or unwanted poles outside the EFT region, the external photon polarizations must be single-valued meromorphic functions of $s_\parallel$, obey exact boundary conditions and Lorenz gauge, and transform covariantly under $1 \leftrightarrow 3$ ($s_\parallel \leftrightarrow u_\parallel$).

### 3.1 Construction for Arbitrary Normal Masses $k_i \ge 0$

In all-incoming wall momenta $p_{i\parallel}$ ($i = 1,2,3,4$, $p_{i\parallel}^2 = -k_i^2$, $\sum_{i=1}^4 p_{i\parallel} = 0$), define the pair-symmetric auxiliary 3-vectors
$$Q_{13} := p_{2\parallel} - p_{4\parallel}, \qquad Q_{24} := p_{1\parallel} - p_{3\parallel}, \qquad (Q_1, Q_2, Q_3, Q_4) := (Q_{13}, Q_{24}, Q_{13}, Q_{24}). \tag{21}$$
Define the meromorphic tangential 4-vectors (zero $y$-component for $\tilde{\zeta}_i$)
$$\tilde{\eta}_i^{(\pm)\,\mu} := \hat{y}^\mu \mp \frac{k_i}{p_{i\parallel}\cdot Q_i}\,Q_i^\mu, \qquad \tilde{\zeta}_i^\mu := \frac{\varepsilon^{\mu\nu\rho 3}\,(p_{i\parallel})_\nu\,(Q_i)_\rho}{p_{i\parallel}\cdot Q_i}, \tag{22}$$
and the corresponding standing-wave four-potentials on the `E-wall` DD strip (and analogously $\tilde{A}_{\eta,i}, \tilde{A}_{\zeta,i}$ on the `M-wall`):
$$A_{\zeta, i}^\mu(x_\parallel, y) = \tilde{\zeta}_i^\mu\,\sqrt{\frac{2}{Y_0}}\sin(k_i y)\,e^{i p_{i\parallel}\cdot x_\parallel}, \qquad A_{\eta, i}^\mu(x_\parallel, y) = \left[\hat{y}^\mu\sqrt{\frac{2}{Y_0}}\cos(k_i y) - i\frac{k_i}{p_{i\parallel}\cdot Q_i}Q_i^\mu\sqrt{\frac{2}{Y_0}}\sin(k_i y)\right] e^{i p_{i\parallel}\cdot x_\parallel}, \tag{23}$$
(for $k_i = 0$, $A_{\eta,i}^\mu = \hat{y}^\mu/\sqrt{Y_0}\,e^{i p_{i\parallel}\cdot x_\parallel}$, free of any $1/k_i$ singularity).

**Proposition 2 (Exact Properties of $\{A_{\eta,i}, A_{\zeta,i}\}$).** *For arbitrary unequal masses $k_i \ge 0$:*
1. *(Exact Boundary Conditions & Gauge)* Both $A_{\zeta,i}$ and $A_{\eta,i}$ satisfy the exact `E-wall` boundary conditions ($A^a|_{0,Y_0} = 0$, $\partial_y A^y|_{0,Y_0} = 0$) and exact 4D Lorenz gauge $\partial_\mu A^\mu = 0$ identically for all complex $s_\parallel$.
2. *(Exact Orthogonality & Identical Meromorphic Norm)* $\tilde{\eta}_i^{(\pm)} \cdot \tilde{\zeta}_i = 0$ and $(\tilde{\eta}_i^{(\pm)})^2 = (\tilde{\zeta}_i)^2 =: \rho_i^2(s_\parallel, t_\parallel) = 1 + O(s_\parallel^{-2})$, a single-valued **rational** function of $s_\parallel$ with zero branch cuts.
3. *(Exact $1 \leftrightarrow 3$ Crossing)* Under $(p_{1\parallel}, k_1) \leftrightarrow (p_{3\parallel}, k_3)$ ($s_\parallel \leftrightarrow u_\parallel$ at fixed $t_\parallel$), $Q_{13}$ is invariant while $Q_{24} \mapsto -Q_{24}$ cancels identically between numerator and denominator on legs 2 and 4. Hence $A_{\zeta,1} \leftrightarrow A_{\zeta,3}$, $A_{\eta,1} \leftrightarrow A_{\eta,3}$, while $A_{\zeta,2}, A_{\eta,2}, A_{\zeta,4}, A_{\eta,4}$ are **identically invariant**.
4. *(Equal-Mass Exact Structure & Pole Confinement)* For equal mass $k_i = m = \pi/Y_0$, all four legs share the single crossing-symmetric rational norm
   $$\rho^2(s_\parallel, -q^2) = 1 - \frac{4m^2(4m^2 + q^2)}{(s_\parallel - u_\parallel)^2}. \tag{24}$$
   For all $Y_0\Lambda \ge 9.98$ ($m \le 0.3148\,\Lambda$) and $q \le \Lambda/\sqrt{2}$, **every pole** of $1/(p_i\cdot Q_i)$ and $1/\rho^2$ lies strictly inside the EFT disk $|s_{\mathrm{pole}}| \le 0.74622\,\Lambda^2 < \Lambda^2$. In the orthonormal physical standing-wave basis $\{|\mathrm{TM}\rangle, |\mathrm{TE}\rangle\}$ (gauge-shifted to $A^0 = 0$), the normalized $2\times 2$ pair matrices for legs $(1,3)$ and $(2,4)$ are **identically equal**:
   $$\frac{\mathbf{A}_{13}}{\rho^2} = \frac{\mathbf{A}_{24}}{\rho^2} = \begin{pmatrix} \cos 2\delta & -i\sin 2\delta \\ -i\sin 2\delta & \cos 2\delta \end{pmatrix}, \qquad \frac{\mathbf{B}_{13}}{\rho^2} = \frac{\mathbf{B}_{24}}{\rho^2} = \begin{pmatrix} +1 & 0 \\ 0 & -1 \end{pmatrix}, \tag{25}$$
   where $\mathbf{A} = \mathbf{M}_{\mathrm{TM}} + \mathbf{M}_{\mathrm{TE}}$, $\mathbf{B} = \mathbf{M}_{\mathrm{TM}} - \mathbf{M}_{\mathrm{TE}}$, and the exact polarization mixing angle is
   $$\sin\delta(s_\parallel, \theta) = \frac{2 m P \sin\theta}{(s_\parallel - u_\parallel)\sqrt{\rho^2}}, \qquad P = \frac{\sqrt{s_\parallel - 4m^2}}{2}. \tag{26}$$

All identities in Proposition 2 are verified in 160-bit interval arithmetic to $< 10^{-40}$ in Stage 3 of [`verify_all.py`](verify_all.py). Note that in the traveling-wave basis $\{|\mathrm{TM}_{\mathrm{tw}}\rangle, |\mathrm{TE}_{\mathrm{tw}}\rangle\}$, $\mathbf{A}/\rho^2$ and $\mathbf{M}_{\mathrm{TE}}/\rho^2$ differ only by the constant diagonal unitary transformation $U = \mathrm{diag}(i, 1)$, so their partial-wave Fourier matrices $\mathbf{H}_\ell$ have identical trace, determinant, and eigenvalues!

---

## §4. 1D-Marginal Bochner Obstruction & Optimal $\mathbb{R}^2$-PSD Bessel Smearing

### 4.1 Theorem 2: Obstruction for All Radial $\mathbb{R}^d$-PSD Kernels ($d \ge 3$)

**Proposition 3 (1D-Marginal Bochner Obstruction).** *Let $w(q) = K(\mathbf{x} - \mathbf{x}')$ be any continuous radial positive semidefinite kernel on $\mathbb{R}^d$ with $d \ge 3$ ($q = |\mathbf{x} - \mathbf{x}'|$) that is not identically zero. Then its 1D restriction satisfies $\bar{\eta}_\beta[w] > -1$ strictly.*

*Proof*: By Bochner's theorem, $w(q) = \int_{\mathbb{R}^d} e^{i\mathbf{k}\cdot\mathbf{q}}\,d\mu(\mathbf{k})$ for a finite, non-trivial, radially symmetric nonnegative Borel measure $d\mu \ge 0$ on $\mathbb{R}^d$. Choosing $\mathbf{q} = (q, 0, \dots, 0)$ yields $w(q) = \int_{-\infty}^\infty e^{i\xi q}\,\hat{w}_1(\xi)\,d\xi$, where the 1D marginal density is
$$\hat{w}_1(\xi) = \int_{|\mathbf{k}_\perp|\in \mathbb{R}^{d-1}} d\mu(\xi, \mathbf{k}_\perp). \tag{27}$$
For $d \ge 3$, integrating out the radial measure on $\mathbb{R}^{d-1}$ expresses $\hat{w}_1(\xi)$ as an integral of $\mu$ over $K = \sqrt{\xi^2 + |\mathbf{k}_\perp|^2} \ge |\xi|$ with the nonnegative, **non-increasing** (in $|\xi|$) weight $(K^2 - \xi^2)^{(d-3)/2}$ (for $d=4$: $\hat{w}_1(\xi) = 4\pi \int_{|\xi|}^\infty \hat{w}_4(K) K \sqrt{K^2 - \xi^2}\,dK$). Hence $\hat{w}_1(\xi) \ge 0$ is even and **monotonically non-increasing** on $[0, \infty)$! Now compute the Weyl moment in Eq. (20) using Parseval's identity for $\frac{q^2}{q^2 + k_n^2} = 1 - \frac{k_n^2}{q^2 + k_n^2}$:
$$\int_0^\infty w(q)\,\frac{q^2}{q^2 + k_n^2}\,dq = \pi\int_0^\infty \hat{w}_1(\xi)\Big(\delta(\xi) - k_n e^{-k_n \xi}\Big)\,d\xi = \pi\int_0^\infty \Big(\hat{w}_1(0) - \hat{w}_1(\xi)\Big) k_n e^{-k_n\xi}\,d\xi \ge 0, \tag{28}$$
with strict inequality unless $\hat{w}_1(\xi)$ is constant (impossible for a finite measure). Summing over $n \ge 1$ with $P(n)^2 > 0$ proves $\int_0^\infty w(q)\,q^2\langle\rho, G_{\mathrm{DD}}(q)\rho\rangle\,dq > 0$, hence $\bar{\eta}_\beta[w] > -1$ strictly! $\square$

### 4.2 Overcoming the Obstruction in $\mathbb{R}^2$: Bessel Modulation $J_0(\alpha q)$

When $d = 2$ (which holds **exactly** for any single equal-mass mode $n = 1$, since $d_{\mathrm{mass}} \equiv 0$ and $r = q = |\mathbf{p} - \mathbf{p}'| \in \mathbb{R}^2$), the weight $(K^2 - \xi^2)^{-1/2}$ is **increasing** toward $|\xi| = K$! Specifically, the ring measure on $|\mathbf{k}| = \alpha$ gives the $\mathbb{R}^2$-PSD kernel $J_0(\alpha q)$, whose 1D marginal $\hat{w}_1(\xi) = \frac{1}{\pi\sqrt{\alpha^2 - \xi^2}}\mathbf{1}_{|\xi| < \alpha}$ **peaks at $|\xi| = \alpha$** rather than $\xi = 0$, allowing $\int_0^\infty w(q)\frac{q^2}{q^2 + k_n^2}\,dq < 0$ and therefore $\bar{\eta}_\beta < -1$!

Explicitly, on the circle $|\mathbf{p}| = |\mathbf{p}'| = P$ ($q(\theta) = 2 P |\sin(\theta/2)|$), the Jacobi–Anger expansion gives the exact nonnegative Fourier series:
$$J_0(\alpha q(\theta)) = \int_0^{2\pi}\frac{d\phi}{2\pi}\,e^{i\alpha P\cos(\phi-\theta_{\mathbf{p}})}e^{-i\alpha P\cos(\phi-\theta_{\mathbf{p}'})} = \sum_{\ell \in \mathbb{Z}} \big[J_\ell(\alpha P)\big]^2\,e^{i\ell\theta}, \qquad \big[J_\ell(\alpha P)\big]^2 \ge 0\;\;\forall\,\ell \in \mathbb{Z},\,\alpha \ge 0. \tag{29}$$

### 4.3 Admissible Families and Global Optimality

We specify two explicit admissible families of crossing-compatible DD-strip functionals:

1. **Admissible Family $\mathcal{F}_{\mathrm{EM}}(\epsilon_{\mathrm{wall}})$ (Electric & Magnetic WGC; Single-Mode $n=1$ Equal-Mass $\mathbb{R}^2$ Sector)**:
   - Strip width $Y_0\Lambda \ge 9.82$ chosen so that the wall-layer fraction of $\rho_1(y)^2 = \frac{4}{Y_0^2}\sin^4(\pi y/Y_0)$ satisfies $\epsilon_{\mathrm{wall}}(Y_0) \le \epsilon_{\mathrm{wall}}$;
   - Transfer window $q_{\max} = \Lambda/\sqrt{2}$ with $\mathbb{R}^2$-PSD kernel
     $$w_\mu(q) = \left(1 - \frac{q}{q_{\max}}\right)_+^4 \int_0^\infty J_0(\alpha q)\,d\mu(\alpha), \qquad d\mu \ge 0, \tag{30}$$
     subject to the exact Weyl-matching constraint $\bar{\eta}_\beta[w_\mu] = -1$ and normalization $\int_0^{q_{\max}} w_\mu(q)\,dq > 0$;
   - Standing-wave polarization tensor $\mathbf{M}_{\mathrm{reg}} \otimes \mathbf{M}_{\mathrm{reg}}$ with $\kappa_1 = 8$ ($\tilde{\kappa}_1 = 4$), `TE+TE` on `E-wall` (Electric) and `TM+TM` on `M-wall` (Magnetic).

   *Global Optimality Over the Cone $d\mu \ge 0$*: Minimizing the linear-fractional ratio $c_{\mathrm{EM}}[\mu] = \frac{\int w_\mu G\,dq}{4\mathrm{loc}\int w_\mu\,dq}$ subject to one linear equality $\int w_\mu(\eta_\beta + 1)\,dq = 0$ over a nonnegative measure cone $d\mu \ge 0$ is a standard linear program whose extreme optimal point is supported on at most two frequencies $\alpha_- \le \alpha_* \le \alpha_+$. Scanning the full multi-frequency LP cone confirms that $c_{\mathrm{EM}}(\alpha)$ increases monotonically through the unique smallest root $\alpha_*$ of $\bar{\eta}_\beta(\alpha_*) = -1$ (where $\bar{\eta}_\beta(\alpha)$ crosses $-1$ from above), so the **single-frequency Dirac measure $\delta(\alpha - \alpha_*)$ is globally optimal** over all $d\mu \ge 0$! To certify exact $\bar{\eta}_\beta = -1$ rigorously in interval arithmetic without relying on an irrational root $\alpha_*$, we take a narrow rational convex bracket $[\alpha_-, \alpha_+]$ straddling $\alpha_*$, certify $\bar{\eta}_\beta(\alpha_-) > -1$ and $\bar{\eta}_\beta(\alpha_+) < -1$ in 160-bit intervals, and form the exact convex mixture $w(q) = (1-q/q_{\max})_+^4[(1-\lambda)J_0(\alpha_- q) + \lambda J_0(\alpha_+ q)] \in \mathcal{F}_{\mathrm{EM}}(\epsilon_{\mathrm{wall}})$, whose exact $\lambda \in (0, 1)$ gives $\bar{\eta}_\beta \equiv -1$ identically!

2. **Admissible Family $\mathcal{F}_{\mathrm{dyon}}(\epsilon_{\mathrm{wall}})$ (Dyonic WGC $\alpha_2$; `TM+TE` on `E-wall`)**:
   - **Single-mode subfamily $\mathcal{F}_{\mathrm{dyon}}^{(1)}(\epsilon_{\mathrm{wall}})$**: Equal-mass $n=1$ (`TM_1 + TE_1`) with $w(q) = (1 - q/q_{\max})_+^4$ ($\alpha = 0$) and $\mathbf{M}_{\mathrm{reg}}^{\mathrm{TM}} \otimes \mathbf{M}_{\mathrm{reg}}^{\mathrm{TE}}$ ($\kappa_1 = 8$). Inherits the **exact same unconditional all-$\ell$, all-$s_\parallel \ge \Lambda^2$ PSD proof** as $\mathcal{F}_{\mathrm{EM}}$!
   - **Two-mode subfamily $\mathcal{F}_{\mathrm{dyon}}^{(2)}(\epsilon_{\mathrm{wall}})$**: Factorized packet weights $c_{\mathrm{TM}} \in \mathbb{R}^2$ on modes $n_{\mathrm{TM}} \in \{\{0,2\}, \{1,3\}\}$ and $c_{\mathrm{TE}} \in \mathbb{R}^2$ on modes $n_{\mathrm{TE}} = \{1,3\}$ with Dong's $\mathbb{R}^4$-PSD cubic kernel $(1-r/q_{\max})_+^3$ ($r^2 = d - t_\parallel$, $d = ((k_1^2-k_3^2)^2 + (k_2^2-k_4^2)^2)/\Lambda^2$), subject to pole clearance $t_\parallel^+ < k_1^2$ and $\epsilon_{\mathrm{wall}} \le 10^{-6}$, optimizing $(Y_0, c_{\mathrm{TM}}, c_{\mathrm{TE}})$ to minimize $c_{\mathrm{dyon}}$.

---

## §5. Complete Proof of Positive Semidefiniteness on Both Physical Cuts

### 5.1 Twice-Subtracted Crossing-Symmetric Dispersion Functional

Following Dong (`arXiv:2610.19149v2`, Eq. 5.27), the twice-subtracted strip dispersion functional for the equal-mass single-mode sector ($d \equiv 0$, $r = q$, $G = 2\sqrt{s_\parallel} P^2 \sin\theta = q\sqrt{-s_\parallel u_\parallel}$) is
$$\mathcal{B}_2[\mathcal{M}] = \oint_{|s_\parallel|=\Lambda^2} \frac{ds_\parallel}{2\pi i} \int_{-q_{\max}^2}^{0} \frac{dt_\parallel}{G}\,\frac{w(q)}{-(s_\parallel - q^2)(u_\parallel - q^2)}\,\operatorname{Tr}\!\left(\mathbf{M}_{\mathrm{reg},13}\otimes \mathbf{M}_{\mathrm{reg},24}\,\mathcal{M}(s_\parallel, t_\parallel)\right), \tag{31}$$
where $\mathbf{M}_{\mathrm{reg},ij} := \frac{1}{\rho^2}\left(\mathbf{M}_{ij} + \tilde{\kappa}_1\frac{m^2 q_{\max}^2}{-(s_\parallel - q^2)(u_\parallel - q^2)}\mathbf{A}_{ij}\right)$ with $\tilde{\kappa}_1 = \kappa_1/2 = 4$.

**Analyticity & Zero EFT Contamination Check**:
- For all $Y_0\Lambda \ge 9.98$ ($m \le 0.3148\,\Lambda$) and $q \le \Lambda/\sqrt{2}$, **every singularity** of the integrand—branch points of $G = q\sqrt{-s_\parallel u_\parallel}$ at $s_\parallel = 0$ and $u_\parallel = 0$ ($4m^2 + q_{\max}^2 \le 0.896\,\Lambda^2 < \Lambda^2$), dispersive poles $s_\parallel = q^2 \le 0.5\Lambda^2$ and $u_\parallel = q^2$, and polarization poles $p_i\cdot Q_i = 0$ and $\rho^2 = 0$ ($|s_{\mathrm{pole}}| \le 0.74622\,\Lambda^2 < \Lambda^2$)—lies **strictly inside** the low-energy contour $|s_\parallel| = \Lambda^2$.
- Expanding at large $|s_\parallel|$, $\frac{1}{G}\,\frac{1}{-(s_\parallel-q^2)(u_\parallel-q^2)} \sim \frac{1}{q s_\parallel^3}$, while $\frac{1}{\rho^2} = 1 + O(s_\parallel^{-2})$ and the regularization term scales as $\tilde{\kappa}_1\frac{m^2 q_{\max}^2}{-(s_\parallel-q^2)(u_\parallel-q^2)} = O(s_\parallel^{-2})$. Therefore, the $O(s_\parallel^{-2})$ corrections from both $1/\rho^2$ and $\tilde{\kappa}_1 \mathbf{A}$ multiply the dispersion measure to $O(s_\parallel^{-5})$ (and $O(s_\parallel^{-7})$ for the cross term), giving **identically zero residue at $s_\parallel = \infty$** for all 4-derivative ($O(s_\parallel^2)$) and 6-derivative ($O(s_\parallel^3)$) EFT couplings!
- Deforming the contour $|s_\parallel| = \Lambda^2$ to the physical cuts $s_\parallel \ge \Lambda^2$ and $u_\parallel \ge \Lambda^2$ (dropping the outer arc by twice-subtracted Regge boundedness on the gapped strip) yields $\mathcal{B}_2^{\mathrm{low}} = \int_{\Lambda^2}^\infty \frac{d\mu^2}{\pi}[\rho_s(\mu^2) + \rho_u(\mu^2)]$. Because $\mathbf{M}_{\mathrm{reg},13}\otimes \mathbf{M}_{\mathrm{reg},24}$, $G$, and $-(s_\parallel-q^2)(u_\parallel-q^2)$ are **identically invariant** under $1 \leftrightarrow 3$ ($s_\parallel \leftrightarrow u_\parallel$), the absorptive kernels on the $s_\parallel$-cut and $u_\parallel$-cut are literally identical.

### 5.2 Theorem 3: Kronecker-Factorized All-$\ell$, All-$s_\parallel \ge \Lambda^2$ PSD Proof

On the physical $s_\parallel$-cut ($s_\parallel \ge \Lambda^2$), using $\frac{-dt_\parallel}{G} = \frac{d\theta}{\sqrt{s_\parallel}}$ and $-(u_\parallel - q^2) = s_\parallel - 4m^2 > 0$ (constant in $\theta$!), the $4\times 4$ angular kernel for each basis frequency $\alpha \ge 0$ in Eq. (30) factors identically on $S^1$ as
$$\mathbf{K}_{\mathrm{full}}(\theta) = \frac{J_0(\alpha q(\theta))}{\sqrt{s_\parallel}\,(s_\parallel - 4m^2)}\,\Big[K_{A0}(\theta)\,\mathbf{M}_{\mathrm{reg}}(\theta)\Big] \otimes \Big[K_B(\theta)\,\mathbf{M}_{\mathrm{reg}}(\theta)\Big], \tag{32}$$
where $K_{A0}(q) = \frac{(1 - q/q_{\max})_+^2}{s_\parallel - q^2}$ and $K_B(q) = (1 - q/q_{\max})_+^2$. By the discrete convolution / Schur product theorem on $S^1$, the $\ell$-th partial-wave matrix $\widehat{\mathbf{K}}_{\mathrm{full}}(\ell) = \int_{-\pi}^\pi d\theta\,e^{-i\ell\theta}\mathbf{K}_{\mathrm{full}}(\theta)$ is
$$\widehat{\mathbf{K}}_{\mathrm{full}}(\ell) = \frac{1}{\sqrt{s_\parallel}\,(s_\parallel - 4m^2)} \sum_{\ell_1 + \ell_2 + \ell_3 = \ell} \big[J_{\ell_1}(\alpha P)\big]^2\,\Big(\widehat{\mathbf{F}}_{A0}(\ell_2) \otimes \widehat{\mathbf{F}}_B(\ell_3)\Big). \tag{33}$$
Since $[J_{\ell_1}(\alpha P)]^2 \ge 0$ for all $\ell_1 \in \mathbb{Z}$ and all $\alpha \ge 0$, and the Kronecker product of two Hermitian PSD matrices is Hermitian PSD, $\widehat{\mathbf{K}}_{\mathrm{full}}(\ell) \succeq 0$ for **all** $\ell \in \mathbb{Z}$, **all** $s_\parallel \ge \Lambda^2$, **all** $Y_0\Lambda \ge 9.82$, and **all** $\alpha \ge 0$ follows immediately once we prove $\widehat{\mathbf{F}}_B(\ell) \succ 0$ and $\widehat{\mathbf{F}}_{A0}(\ell) \succ 0$ for all $\ell \in \mathbb{Z}$!

**Step 1: Exact Rational Bernstein Certificates for Scalar $\mathbb{R}^2$ and $\mathbb{R}^4$ Transfer Kernels (Stage 4)**.
Before adding polarizations, we verify that the scalar transfer kernels $f_2(v) = (1-v)_+^2/(1-b^2 v^2)$ on $\mathbb{R}^2$ and $f_3(v) = (1-v)_+^3/(1-b^2 v^2)$ on $\mathbb{R}^4$ are strictly PSD for all $b = q_{\max}/\sqrt{s_\parallel} \le 1/\sqrt{2} < 3/4$:
- In $\mathbb{R}^2$, the Hankel-transform positivity reduces to positivity of the degree-5 rational polynomial $Q_2(p) = \frac{7}{6} - 7p + 16p^2 - \frac{65}{4}p^3 + \frac{15}{2}p^4 - \frac{5}{4}p^5$ on $p = b^2 \in [0, 3/4]$. Expanding $Q_2$ in the Bernstein basis on $[0, 3/8]$ and $[3/8, 3/4]$ in exact rational arithmetic (`fractions.Fraction`) gives strictly positive Bernstein coefficients everywhere with exact minimum $8651/196608 \approx 0.044001 > 0$.
- In $\mathbb{R}^4$ (re-certifying Dong `arXiv:2610.19149v2` App. D), the degree-6 polynomial $Q_3(p)$ has all strictly positive Bernstein coefficients on $[0, 3/8]$ and $[3/8, 3/4]$ with exact minimum $233537/4718592 \approx 0.049493 > 0$.

**Step 2: Exact $2\times 2$ Partial-Wave Determinant Reduction**.
Change variables to $u = \theta/\theta_{\max} \in [0, 1]$, $x = |\ell|\theta_{\max} \in [0, \infty)$, $z = \sqrt{\tau} = \Lambda/\sqrt{s_\parallel} \in [0, 1]$, and $\mu = m/\Lambda \in [0, 0.32]$ (covering all $Y_0\Lambda \ge \pi/0.32 = 9.818$). Setting $\epsilon_s = \mu q_{\max} z^2$, $\sin\delta = \epsilon_s \hat{s}_\delta(u)$, $\sin 2\delta = \epsilon_s \widehat{\sin 2\delta}(u)$, and $\mathrm{reg\_hat}(u) = [(1 - q^2/s_\parallel)(1 - 4\mu^2 z^2)]^{-1}$, the $2\times 2$ standing-wave Fourier matrix $2\,\widehat{\mathbf{F}}(\ell)/(2\theta_{\max})$ is **real symmetric** (hence Hermitian, with $\widehat{\mathbf{F}}(-\ell)$ having identical eigenvalues):
$$\mathbf{H}(x; z, \mu) = \begin{pmatrix} \epsilon_s^2(a_0 + \kappa_1 r_0) & -\epsilon_s(b_t + \epsilon_s^2 \kappa_1 r_o) \\ -\epsilon_s(b_t + \epsilon_s^2 \kappa_1 r_o) & 2 c_0 + \epsilon_s^2(a_0 + \kappa_1 r_0) \end{pmatrix}, \tag{34}$$
where $c_0 = \int_0^1 g(u)\cos(xu)\,du$, $r_0 = \int_0^1 g\,\mathrm{reg\_hat}\cos(2\delta)\cos(xu)\,du$, $a_0 = \int_0^1 g(-2\hat{s}_\delta^2)\cos(xu)\,du$, $b_t = \int_0^1 g\,\widehat{\sin 2\delta}\sin(xu)\,du$, and $r_o = \int_0^1 g\,\mathrm{reg\_hat}\,\widehat{\sin 2\delta}\sin(xu)\,du$, with $g(u) = (1 - q/q_{\max})^2$ (Factor B) or $g(u) = (1-q/q_{\max})^2/(1-q^2/s_\parallel)$ (Factor A0). Note that for `TM`, $\mathbf{M}_{\mathrm{TM}}(\theta)$ is obtained from $\mathbf{M}_{\mathrm{TE}}(\theta)$ by swapping basis indices $0 \leftrightarrow 1$ and $\theta \mapsto -\theta$, which preserves the exact same trace and determinant!

By Sylvester's criterion, $\mathbf{H}(x; z, \mu) \succ 0$ holds if and only if $c_0 > 0$, $2c_0 + \epsilon_s^2(a_0 + \kappa_1 r_0) > 0$, and
$$\frac{\det \mathbf{H}(x; z, \mu)}{\epsilon_s^2} = 2 c_0(a_0 + \kappa_1 r_0) + \epsilon_s^2(a_0 + \kappa_1 r_0)^2 - (b_t + \epsilon_s^2 \kappa_1 r_o)^2 > 0. \tag{35}$$

**Step 3: Analytic Tail Certificate for All $x \ge X_0$ via 3-Step Integration by Parts (Stage 5A)**.
At the endpoints $u = 0, 1$, the five integrands satisfy exact vanishing conditions (verified to $< 10^{-35}$ in Stage 5): $g(1) = g'(1) = 0$, $a_{\mathrm{fn}}(0)=a'_{\mathrm{fn}}(0)=a_{\mathrm{fn}}(1)=a'_{\mathrm{fn}}(1)=0$, and $b_{\mathrm{fn}}(0)=b_{\mathrm{fn}}(1)=b'_{\mathrm{fn}}(1)=0$. Integrating by parts three times yields the exact asymptotic lower/upper bounds valid for **every** $x > 0$:
$$\begin{aligned}
x^2 c_0(x) &\ge -g'(0) - \frac{M_c}{x}, & M_c &= |g''(1)| + \|g'''\|_{L^1[0,1]}, \\
x^2 r_0(x) &\ge -r'(0) - \frac{M_r}{x}, & M_r &= |r''(1)| + \|r'''\|_{L^1[0,1]}, \\
x^2 |a_0(x)| &\le \frac{M_a}{x}, & M_a &= |a''(1)| + \|a'''\|_{L^1[0,1]}, \\
x^2 |b_t(x)| &\le \frac{M_b}{x}, & M_b &= |b''(0)| + |b''(1)| + \|b'''\|_{L^1[0,1]},
\end{aligned} \tag{36}$$
and similarly $x^2 |r_o(x)| \le M_{ro}/x$. Substituting Eq. (36) into Eq. (35) proves that for all $x \ge X_0$, the $x^4$-scaled determinant is strictly positive whenever the explicit scalar tail margin
$$2\left(-g'(0) - \frac{M_c}{X_0}\right)\left(\kappa_1\left(-r'(0) - \frac{M_r}{X_0}\right) - \frac{M_a}{X_0}\right) - \left(\frac{M_b + \epsilon_s^2 \kappa_1 M_{ro}}{X_0}\right)^2 > 0 \tag{37}$$
holds (and both parenthesized factors are $> 0$). In Stage 5 of [`verify_all.py`](verify_all.py), using exact 3rd-order interval Taylor jets (`Dual3`) on adaptive $(z, \mu)$ cells covering $[0, 1] \times [0, 0.32]$ with $\kappa_1 = 8$, Eq. (37) is certified strictly positive with:
- **Factor B**: $X_0 = 16$ across 61 adaptive cells (minimum tail margin $+2.607 > 0$);
- **Factor A0**: $X_0 = 24$ across 127 adaptive cells (minimum tail margin $+6.284 > 0$).

**Step 4: Compact-Box 160-Bit Filon–Taylor + 2-Step IBP Certificate on $[0, X_0] \times [0,1] \times [0,0.32]$ (Stage 5B)**.
On the remaining compact region $x \in [0, X_0]$, Stage 5 evaluates exact 2nd-order Filon–Taylor quadrature on $[0, 4]$ (with rigorous remainder $\frac{h^2}{24}\|f''\|_{L^1}$) and the exact $x^2$-scaled 2-step IBP formula $x^2 c_0 = -g'(0) - \int_0^1 g''(u)\cos(xu)\,du$ on $[4, X_0]$ (with rigorous 1st-order Filon remainder $\frac{h}{4}\|f'''\|_{L^1}$). Across the entire compact domain $[0, X_0] \times [0, 1] \times [0, 0.32]$:
- **Factor B**: Certified across 1,994 boxes with minimum scaled determinant lower bound $+8.769 \times 10^{-2} > 0$;
- **Factor A0**: Certified across 6,351 boxes with minimum scaled determinant lower bound $+1.974 \times 10^{-2} > 0$.

This completes the **unconditional proof of PSD positivity** on both cuts for all $\ell \in \mathbb{Z}$, all $s_\parallel, u_\parallel \ge \Lambda^2$, all $Y_0\Lambda \ge 9.82$, and all $\alpha \ge 0$, covering the entire single-mode Electric (`TE_1+TE_1`), Magnetic (`TM_1+TM_1`), Dyonic (`TM_1+TE_1`), and Pure $F^4$ (`E+M` average) families!

**Step 5: Multi-Mode Dyonic $16\times 16$ Standing-Wave Hermitian PD Check (Stage 5C)**.
For the tighter 2-mode dyonic subfamilies `TM{0,2}xTE{1,3}` ($Y_0\Lambda = 44.5$) and strictly gapped `TM{1,3}xTE{1,3}` ($Y_0\Lambda = 58.0$), we use Dong's $\mathbb{R}^4$-PSD cubic transfer kernel $(1-r/q_{\max})_+^3$ (certified in Stage 4) with unnormalized meromorphic standing-wave polarization tensor $\mathbf{M}_{\mathrm{TM}\otimes\mathrm{TE}} + 4\frac{k_{\max}^2 q_{\max}^2}{-(s_\parallel-r^2)(u_\parallel-r^2)}\mathbf{A}$ (zero square roots, identical on both $s_\parallel$ and $u_\parallel$ cuts). Exact Cholesky factorization in Stage 5C verifies that the full $16\times 16$ joint `(mode pair) x (polarization)` matrix is Hermitian (error $< 10^{-15}$) and strictly positive definite across $s_\parallel/\Lambda^2 \in \{1, 4, 25\}$ and $\ell \in \{0, 1, 2, 5\}$. (Unlike the single-mode equal-mass families above, which enjoy the unconditional all-$\ell$, all-$s_\parallel$ interval proof of Steps 3–4, the 2-mode $16\times 16$ joint-polarization PSD is verified on this finite $(s_\parallel, \ell)$ grid; both families are therefore reported side by side in the Master Table.)

---

## §6. Detailed Optimization Results & Comparison with Literature

### 6.1 Electric & Magnetic WGC Scaling Across Wall Tolerances

For the single-mode $n=1$ profile $u_1(y)^2 = \frac{2}{Y_0}\sin^2(\pi y/Y_0)$, the exact contact integral is $\langle\rho_1, \rho_1\rangle = \frac{3}{2Y_0}$, and the exact wall-layer fraction inside $[0, \Lambda^{-1}] \cup [Y_0-\Lambda^{-1}, Y_0]$ is
$$\epsilon_{\mathrm{wall}}(Y_0) = \frac{16}{3\pi}\left(\frac{3}{8}x_1 - \frac{1}{4}\sin 2x_1 + \frac{1}{32}\sin 4x_1\right) \simeq \frac{16\pi^4}{15\,(Y_0\Lambda)^5}, \qquad x_1 = \frac{\pi}{Y_0\Lambda}. \tag{38}$$
Because $\epsilon_{\mathrm{wall}} \propto (Y_0\Lambda)^{-5}$, reducing $\epsilon_{\mathrm{wall}}$ by a factor of $10$ requires enlarging $Y_0\Lambda$ by only $10^{1/5} \approx 1.585$. The Dirichlet graviton projections of $\rho_1$ are exact rational multiples of $1/(\pi\sqrt{Y_0})$ for odd $n \ge 1$:
$$P_1(n) = \frac{-8\sqrt{2}}{\pi\sqrt{Y_0}\,n(n^2 - 4)} \quad (n\text{ odd}), \qquad \sum_{n\ge 1\text{ odd}} P_1(n)^2 = \frac{3}{2Y_0}. \tag{39}$$
At $\bar{\eta}_\beta = -1$, the gravitational allowance grows as $c_{\mathrm{elec}} = c_{\mathrm{mag}} \propto (Y_0\Lambda)^2 \propto \epsilon_{\mathrm{wall}}^{-2/5}$ (from $2.445$ at $\epsilon_{\mathrm{wall}} = 10^{-3}$, to $39.32$ at $\epsilon_{\mathrm{wall}} = 10^{-6}$, to $248.4$ at $\epsilon_{\mathrm{wall}} = 10^{-8}$), whereas $c_{\beta^2}$ decays as $O((Y_0\Lambda)^{-2}) \propto \epsilon_{\mathrm{wall}}^{+2/5}$ (from $+0.323$ at $10^{-3}$ down to $+0.0176$ at $10^{-6}$ and $+0.0025$ at $10^{-8}$), and $\langle q^2 \rangle < 0$ remains strictly negative and tiny ($O(10^{-3}\Lambda^2)$) across all wall tolerances.

### 6.2 Dyonic WGC Optimization & Favorable Double-Weyl Sign

In the dyonic `TM+TE` channel, the single-mode $n=1$ profile has $\rho_{\mathrm{TM},1}(y)\rho_{\mathrm{TE},1}(y) = \frac{1}{Y_0^2}\sin^2(2\pi y/Y_0)$, whose wall fraction decays as $O((Y_0\Lambda)^{-3})$:
$$\epsilon_{\mathrm{wall}}^{\mathrm{TM_1+TE_1}}(Y_0) = \frac{2}{Y_0\Lambda}\left(1 - \frac{\sin(4\pi/(Y_0\Lambda))}{4\pi/(Y_0\Lambda)}\right) \simeq \frac{16\pi^2}{3(Y_0\Lambda)^3}. \tag{40}$$
Consequently, at $\epsilon_{\mathrm{wall}} \le 10^{-6}$ the unconditionally all-$\ell$ certified single-mode `TM_1+TE_1` requires $Y_0\Lambda = 375$ and yields $c_{\mathrm{dyon}} \in [97.42, 97.45]$ (and $c_{\mathrm{dyon}} \in [6.186, 6.189]$ at $\epsilon_{\mathrm{wall}} \le 10^{-3}$, $Y_0\Lambda = 38$).

Using two modes on each polarization cancels the wall amplitude of `TM` via destructive interference at $y = 0, Y_0$ while retaining pole clearance $(t_\parallel^+)_{\max} < k_1^2$:
- **Even-TM `TM{0,2}xTE{1,3}`** at $Y_0\Lambda = 44.5$ with rational weights $c_{\mathrm{TM}} = (1000, -705)$ and $c_{\mathrm{TE}} = (1000, -241)$ achieves $\epsilon_{\mathrm{wall}} \le 9.28 \times 10^{-7} < 10^{-6}$, pole clearance $0.179 < 1$, and **$c_{\mathrm{dyon}} \in [4.24638, 4.25165]$** (a $23\times$ sharpening over single-mode `TM_1+TE_1`!).
- **Strictly gapped `TM{1,3}xTE{1,3}`** (avoiding the massless $n=0$ `TM` mode altogether) at $Y_0\Lambda = 58.0$ with rational weights $c_{\mathrm{TM}} = (1000, -1041)$ and $c_{\mathrm{TE}} = (1000, -260)$ achieves $\epsilon_{\mathrm{wall}} \le 9.32 \times 10^{-7} < 10^{-6}$, pole clearance $0.188 < 1$, and **$c_{\mathrm{dyon}} \in [8.56444, 8.57467]$**.

Remarkably, in **all** dyonic constructions at $\epsilon_{\mathrm{wall}} \le 10^{-4}$ (both single-mode and 2-mode), the double-Weyl coefficient $c_{\beta^2}^{\mathrm{dyon}}$ is certified **strictly negative** ($c_{\beta^2}^{\mathrm{dyon}} \approx -0.006 < 0$), matching the $-4q^2$ flat-space `xy->xy` sign in Eq. (10). Because it enters the LHS of the dispersion inequality $\mathcal{B}_2^{\mathrm{low}} \ge 0$ with a negative sign, moving it to the RHS yields $\Lambda^4 \alpha_2 \ge -c_{\mathrm{dyon}}\frac{\Lambda^2}{M_{\mathrm{Pl}}^2} + |c_{\beta^2}^{\mathrm{dyon}}|\frac{\Lambda^6 \beta^2}{M_{\mathrm{Pl}}^2} \ge -c_{\mathrm{dyon}}\frac{\Lambda^2}{M_{\mathrm{Pl}}^2}$, **strictly strengthening** the dyonic WGC bound for any $\beta \in \mathbb{R}$.

### 6.3 Comparison with Flat-Space and Scalar DD-Strip Bounds

- **Flat Minkowski space** (`arXiv:2203.08164`, Eq. 892–897): $8(\alpha_1 + \alpha_2) \ge -\frac{24.257}{M^2 M_{\mathrm{Pl}}^2}\log(M/m_{\mathrm{IR}}) + \frac{33.328}{M^2 M_{\mathrm{Pl}}^2}$, which diverges logarithmically as $m_{\mathrm{IR}} \to 0$. Our DD-strip construction eliminates the IR logarithm completely and replaces it with finite, explicit, geometry-dependent numbers—for example, at $\epsilon_{\mathrm{wall}} \le 10^{-6}$, $4\alpha_1 \mp \beta/M_{\mathrm{Pl}}^2 \ge -39.321\,\Lambda^{-2} M_{\mathrm{Pl}}^{-2}$ (all-$\ell$ certified) and $\alpha_2 \ge -4.252\,\Lambda^{-2} M_{\mathrm{Pl}}^{-2}$ (2-mode) / $-97.454\,\Lambda^{-2} M_{\mathrm{Pl}}^{-2}$ (single-mode all-$\ell$ certified).
- **Scalar DD strip** (`arXiv:2610.19149v2`, Eq. 5.44): For four identical scalars with $n \in \{1, 3\}$ at $Y_0\Lambda \approx 40$, Dong obtains $g_2 + 1.14 \times 10^3 G_N \Lambda^2 \ge 0$ (which in $M_{\mathrm{Pl}}^2 = (8\pi G_N)^{-1}$ units corresponds to $g_2 \ge -45.4\,\Lambda^2/M_{\mathrm{Pl}}^2$, where the 4-scalar contact coefficient is $2 g_2$, comparable in normalization to $16\alpha_1$). Our `E+M` 2-mode pure-$F^4$ bound $4\alpha_1 \ge -8.82\,\Lambda^{-2} M_{\mathrm{Pl}}^{-2}$ ($16\alpha_1 \ge -35.28\,\Lambda^{-2} M_{\mathrm{Pl}}^{-2}$) and dyonic 2-mode bound $16\alpha_2 \ge -68.03\,\Lambda^{-2} M_{\mathrm{Pl}}^{-2}$ sit squarely on the exact same $O(10)$ scale—while our Bessel-modulated $\mathbb{R}^2$-PSD functional solves the qualitatively new photon–graviton challenge of isolating $4\alpha_1 \mp \beta/M_{\mathrm{Pl}}^2$ exactly despite the nonlocal Weyl operator!
- **RG Running & Black-Hole WGC**: As noted in Dong (`arXiv:2610.19149v2`, §7), in four-dimensional Einstein–Maxwell theory with only the photon and graviton massless, the WGC combinations run logarithmically positively toward the IR at one loop (`Charles 2019`, `Arkani-Hamed et al. 2022`). Because our matching allowances $-c_{\mathrm{elec}}, -c_{\mathrm{mag}}, -c_{\mathrm{dyon}}$ at $\Lambda_{\mathrm{EFT}}$ are strictly **finite** (independent of any IR cutoff $m_{\mathrm{IR}}$), a finite interval of IR logarithmic running suffices to turn the effective black-hole extremality shift strictly positive for sufficiently large charged black holes.

---

## §7. Machine Verification Cross-Reference

All algebraic identities, mode sums, rational certificates, all-$\ell$ polarization PSD proofs, and EFT bounds in this document are verified from scratch by [`verify_all.py`](verify_all.py) using **pure Python standard library** (`python3 -IS verify_all.py`, zero third-party packages) and custom 160-bit outward-rounded dyadic interval arithmetic (`IV`, `Dual3`). Every stage in [`verification_output.txt`](verification_output.txt) passes with exit code `0`:

| Stage | What Is Certified | Method / Precision | Result |
| :---: | :--- | :--- | :--- |
| **Stage 1** | All 6 flat-space Einstein–Maxwell channels (`++--`, `++++`, `+++-`, `xx`, `yy`, `xy`) & bulk EM duality $F \mapsto \tilde{F}$ | Exact rational kinematics, 160-bit `IV` | PASS (`< 1e-35`, duality `8.83e-44`) |
| **Stage 2** | DD-strip graviton decomposition, exact Neumann/$n=0$ decoupling, nonlocal Weyl Eq. (15), double-Weyl Eqs. (15)–(16) | First-principles 4D mode sum (Dirichlet + Neumann) | PASS (`G_N0 ~ 1e-13`, exact match) |
| **Stage 3** | Meromorphic standing-wave polarizations $\{A_\eta, A_\zeta\}$ (unequal & equal mass), $1\leftrightarrow 3$ crossing, $B/\rho^2 = \mathrm{diag}(+1,-1)$, pair equality $\mathbf{M}_{13} = \mathbf{M}_{24}$, pole confinement | 160-bit `IV` | PASS (`< 1e-40`, $|s_{\mathrm{pole}}| \le 0.74622 < 1$) |
| **Stage 4** | Scalar $\mathbb{R}^2$ and $\mathbb{R}^4$ transfer PSD certificates $Q_2 > 0$, $Q_3 > 0$ on $[0, 3/4]$ | Exact `fractions.Fraction` Bernstein basis | PASS (`min Q_2 = 8651/196608`, `min Q_3 = 233537/4718592`) |
| **Stage 5** | All-$\ell \in \mathbb{Z}$, all-$s_\parallel \ge \Lambda^2$, all-$Y_0\Lambda \ge 9.82$, all-$\alpha \ge 0$ PSD proof for Factor B & Factor A0 ($\kappa_1 = 8$); plus $16\times 16$ standing-wave Hermitian PD Cholesky checks for 2-mode dyonic | 3-step IBP tail + 160-bit Filon–Taylor / 2-step IBP adaptive cells (8,345 boxes total) + Cholesky | PASS (`min tail +2.607 / +6.284`, `min det lb +1.974e-2`, all Cholesky PD) |
| **Stage 6** | All certified EFT bounds (6 Electric/Magnetic rows $\epsilon_{\mathrm{wall}} \in [10^{-8}, 10^{-3}]$, 4 single-mode dyonic rows, 2 two-mode dyonic rows, 2 pure-$F^4$ rows), exact $\bar{\eta}_\beta = -1$ convex brackets, Möbius enclosures, analytic $1/n^2$ tail bounds | 160-bit `IV` + `Dual3` adaptive quadrature | PASS (all intervals certified, exit code `0`, `226.41s`) |

---

## References (Verified Opened Sources Only)

1. Z. Dong, *Infrared-Finite Positivity Bounds in 4D Gravity*, `arXiv:2610.19149v2` (Nov 2026), [https://arxiv.org/html/2610.19149v2](https://arxiv.org/html/2610.19149v2) — DD-strip graviton decomposition (Eq. 4.15), crossing-symmetric twice-subtracted strip functional (Eq. 5.27), scalar bound (Eq. 5.44), Appendix D ($\mathbb{R}^4$ Bernstein certificate), and Sec. 7 (open problem statement on polarized photon–graviton scattering).
2. J. Henriksson, B. McPeak, F. Russo, and A. Vichi, *Rigorous bounds on light-by-light scattering*, JHEP 06 (2022) 158, `arXiv:2203.08164` — four-dimensional Einstein–Maxwell EFT Lagrangian and helicity/linear amplitudes, Reissner–Nordström extremality shift (Eq. 182–189), and flat-space IR-divergent bound $g_2 \ge -24.257 \log(M/m_{\mathrm{IR}})/(M^2 M_{\mathrm{Pl}}^2) + 33.328/(M^2 M_{\mathrm{Pl}}^2)$ (Eq. 892–897).
3. Classical mathematical theorems used directly inside our self-contained proof: Bochner's theorem (radial positive-definite functions on $\mathbb{R}^d$), Askey–Gasper radial PSD theorem, Jacobi–Anger / Graf addition formula for $J_0(\alpha|\mathbf{p}-\mathbf{p}'|)$, and Sylvester's / Schur's product criteria for Hermitian PSD matrices.
