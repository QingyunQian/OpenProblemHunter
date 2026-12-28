# Two-Loop Weak-Field Resurgence of the Euler–Heisenberg Lagrangian in Constant Parallel Electric and Magnetic Fields

**Problem:** PC-006592 (`PC-6592`)  
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## Executive Summary

We give a complete analytic and numerically verified characterization of the Borel-plane singularity structure, exponentially small non-perturbative sectors, fluctuation terms, and multi-sheet resurgent trans-series of the renormalized two-loop Euler–Heisenberg effective Lagrangian $\mathcal{L}^{(2)}(E, B) = \mathcal{L}^{(2,\mathrm{1PI})}(E, B) + \mathcal{L}^{(2,\mathrm{1PR})}(E, B)$ in four-dimensional **spinor QED** and **scalar QED** in constant parallel electric and magnetic fields $E, B > 0$, expanded in $g = eE/m^2 \to 0^+$ at fixed arbitrary ratio $r = B/E > 0$.

Using exact proper-time / worldline representations (Ritus; Körs–Schmidt; Gies–Karbstein) and exact Borel-Laplace inversion of the on-shell mass-renormalization logarithm, we derive closed-form single-integral representations for the exact two-loop Borel transforms $\mathcal{B}^{(2,\mathrm{1PI})}(t; r)$ and $\mathcal{B}^{(2,\mathrm{1PR})}(t; r)$ in the entire complex Borel plane. Five main theorems establish:

1. **Exact Borel Transforms and Electric–Magnetic Duality (Theorem 1):** Both $\mathcal{B}^{(2,\mathrm{1PI})}(t; r)$ and $\mathcal{B}^{(2,\mathrm{1PR})}(t; r)$ admit exact closed-form integral representations for all $r \ge 0$ and satisfy the exact duality identity $\mathcal{B}^{(2)}(t; r) = -i r^3 \mathcal{B}^{(2)}(i r t; 1/r)$, mapping the electric family $t_n^E = \pm n\pi$ bijectively onto the magnetic family $t_k^B = \pm i k\pi/r$.
2. **Fate of the Leading $n=1$ Electric and $k=1$ Magnetic Poles in 1PI (Theorem 2):** On-shell mass renormalization cancels all $\delta^{-2}\ln\delta$, $\delta^{-2}$, and $\delta^{-1}\ln\delta$ singularities identically at $t = \pi - \delta$ for every $r \ge 0$. The one-loop simple pole at $t = \pi$ becomes a **superposition of a simple pole and a double-logarithmic branch point**:
   $$\mathcal{B}^{(2,\mathrm{1PI})}(t; r) = \frac{R_2(r)}{\pi - t} + A_2(r)\ln^2(\pi - t) + A_1(r)\ln(\pi - t) + O(1),$$
   with exact closed-form coefficients:
   - **Spinor QED:** $R_2^{\mathrm{sp}}(r) = \dfrac{r\coth(\pi r)}{8\pi} + \dfrac{r^2}{16\pi^2}$, $\; A_2^{\mathrm{sp}}(r) = -\dfrac{r(1+r^2)\coth(\pi r)}{12\pi^2} = -\dfrac{2}{3}(1+r^2)\pi R_1^{\mathrm{sp}}(r)$.
   - **Scalar QED:** $R_2^{\mathrm{sc}}(r) = \dfrac{r}{16\pi\sinh(\pi r)}$, $\; A_2^{\mathrm{sc}}(r) = -\dfrac{r(1+r^2)}{24\pi^2\sinh(\pi r)} = -\dfrac{2}{3}(1+r^2)\pi R_1^{\mathrm{sc}}(r)$.
   
   The spinor-only excess $+\frac{r^2}{16\pi^2}$ yields $+\frac{\alpha}{16\pi^2}(eB)^2 e^{-\pi m^2/(eE)}$ in $\operatorname{Im}\mathcal{L}^{(2,\mathrm{1PI})}_{\mathrm{sp}}$, which is the exact $O(\alpha)$ Schwinger anomalous magnetic moment shift $\delta m^2_{\mathrm{LLL}} = -\frac{\alpha}{2\pi} eB$ of the spin-polarized lowest Landau level (while excited Landau levels cancel between opposite spins, and spin-$0$ scalar QED has zero shift). The universal spin-independent double-log coefficient $A_2(r) = -\frac{2}{3}(1+r^2)\pi R_1(r)$ generates a leading fluctuation correction $-\frac{4\alpha}{3}(1+r^2)\, g\ln(1/g) + O(g)$ in $\operatorname{Im}\mathcal{L}^{(2,\mathrm{1PI})}_1 / \operatorname{Im}\mathcal{L}^{(1)}_1$, matching the soft-photon Larmor/bremsstrahlung self-energy logarithm and resolving the pure-field ($r \to 0^+$) empirical $(2n)^{-3/4}$ fit of Dunne–Harris (`arXiv:2101.10409`) as the exact $\ln(2n)/(2n)$ Darboux tail of $\ln^2(1 - t/\pi)$.
3. **Fate of Higher $n \ge 2$ Electric and $k \ge 2$ Magnetic Poles in 1PI (Theorem 3):** For every $n \ge 2$, the $n - 1$ internal double-zero pinches $u = \ell/n + O(\sqrt{\delta})$ ($\ell = 1, \dots, n-1$) promote the simple pole at $t = n\pi$ to an **algebraic branch point of order $-3/2$**:
   $$\mathcal{B}^{(2,\mathrm{1PI})}(t; r) \sim \frac{C_n^{(-3/2)}(r)}{(n\pi - t)^{3/2}} + \frac{R_{2,n}(r)}{n\pi - t} + \dots,$$
   with exact parallel-field Lebedev–Ritus amplitudes
   $$C_{\mathrm{sp}, n}^{(-3/2)}(r) = -\frac{r^{3/2}\coth(n\pi r)\sqrt{\sinh(n\pi r)}}{32}\sum_{\ell=1}^{n-1}\frac{1}{\sqrt{\sinh(\ell\pi r)\sinh((n-\ell)\pi r)}},$$
   $$C_{\mathrm{sc}, n}^{(-3/2)}(r) = \frac{(-1)^n r^{3/2}}{64\sqrt{\sinh(n\pi r)}}\sum_{\ell=1}^{n-1}\frac{1}{\sqrt{\sinh(\ell\pi r)\sinh((n-\ell)\pi r)}},$$
   giving the universal spin-independent ratio $\operatorname{Im}\mathcal{L}^{(2,\mathrm{1PI})}_{n,\mathrm{lead}} / (\alpha\pi \operatorname{Im}\mathcal{L}^{(1)}_n) = -n^2 c_n^{\mathrm{eff}}(r) g^{-1/2}$, smoothly reducing to the one-field Lebedev–Ritus coefficient $c_n = \frac{1}{2\sqrt{n}}\sum_{\ell=1}^{n-1}[\ell(n-\ell)]^{-1/2}$ as $r \to 0^+$ and exhibiting magnetic-confinement enhancement $c_n^{\mathrm{eff}}(r) \sim \frac{n-1}{n}\sqrt{\frac{\pi r}{2}}$ as $r \to \infty$.
4. **Complete 1PR Singularity and Fluctuation Structure (Theorem 4):** The 1PR diagram $\mathcal{L}^{(2,\mathrm{1PR})} = \frac{1}{4}[(\partial_B\mathcal{L}^{(1)})^2 - (\partial_E\mathcal{L}^{(1)})^2]$ yields a pure logarithmic branch point at $t = \pm\pi$, $\mathcal{B}^{(2,\mathrm{1PR})}(t; r) = 2\pi^2 \alpha_{E,1}(r) b_E'(0; r)\ln(\pi - t) + \dots$ (producing an all-orders asymptotic integer-power fluctuation series starting at $O(g^3) e^{-\pi/g}$, subleading to 1PI's $O(g^2)$, and predicting the exact pure-field scalar large-order constant $\frac{14}{45\pi} \approx 0.09903$, matching the empirical $0.1$ of Gupta–Thalapillil `arXiv:2311.05688`), together with lateral triple/double/simple poles and logarithmic branch points at $t = \pm n\pi$ ($n \ge 2$) encoding real quadratic multi-instanton terms $\propto g^0 e^{-n\pi/g}$.
5. **Principal-Sheet Holomorphy vs. Higher-Sheet Mixed $(E, B)$ Actions (Theorem 5):**
   - **Principal Borel sheet:** Both $\mathcal{B}^{(2,\mathrm{1PI})}(t; r)$ and $\mathcal{B}^{(2,\mathrm{1PR})}(t; r)$ are **strictly holomorphic** on the entire cut plane $\Omega_r := \mathbb{C} \setminus \bigl((-\infty,-\pi]\cup[\pi,\infty)\cup(-i\infty,-i\pi/r]\cup[i\pi/r,i\infty)\bigr)$. No mixed $(E, B)$ singularity exists on the principal sheet; hence perturbative weak-field large-order asymptotics are governed solely by the pure-electric ($n\pi$) and pure-magnetic ($\pm i k\pi/r$) axis families, and on the physical positive real axis $g > 0$, $\operatorname{Im}\mathcal{L}^{(2)}(g, r)$ involves only pure-electric exponentials $e^{-n\pi/g}$.
   - **Higher Riemann sheets and full resurgent trans-series:** The complete Stokes-closed two-loop resurgent trans-series in the complex $g$-plane **strictly requires mixed electric–magnetic actions**
     $$S_{m,k}^{\pm}(r) = m\pi \pm i \frac{k\pi}{r} \quad\Longleftrightarrow\quad \exp\!\left(-\frac{m\pi m_e^2}{eE} \mp i \frac{k\pi m_e^2}{eB}\right) \qquad (m, k \ge 1)$$
     in **both 1PI and 1PR** and **both spinor and scalar QED**. Explicitly, the exact analytic Borel discontinuity $\operatorname{Disc}_{[m\pi, \infty)}\mathcal{B}^{(2,\mathrm{1PI})}(t; r)$ (the Borel transform of the $m$-instanton fluctuation series $\Phi_m^{(2,\mathrm{1PI})}(g; r)$) develops non-zero simple poles at $t = m\pi \pm i k\pi/r$ on the second Riemann sheet with exact factorized residues
     $$\operatorname{Res}_{t = m\pi + i k\pi/r}\operatorname{Disc}_{[m\pi,\infty)}\mathcal{B}^{(2,\mathrm{1PI})}_{\mathrm{sp}}(t; r) = +\frac{r\coth(m\pi r)\coth(k\pi/r)}{4\pi},$$
     $$\operatorname{Res}_{t = m\pi + i k\pi/r}\operatorname{Disc}_{[m\pi,\infty)}\mathcal{B}^{(2,\mathrm{1PI})}_{\mathrm{sc}}(t; r) = -\frac{(-1)^{m+k} r}{32\pi\sinh(m\pi r)\sinh(k\pi/r)},$$
     proving $\Delta_{\pm ik\pi/r}\Delta_{m\pi}\mathcal{L}^{(2,\mathrm{1PI})} \neq 0$ (and analogously for $\mathcal{L}^{(2,\mathrm{1PR})}$, where second-sheet mixed poles up to order $3$ arise directly from Borel convolution). Thus, unlike the meromorphic one-loop case where all iterated alien derivatives vanish identically, the two-loop trans-series is genuinely two-action resurgent with lattice $\mathbb{Z}_{\ge 0}\pi \oplus i\mathbb{Z}(\pi/r)$.

---

## 1. Conventions, Borel Normalization, and One-Loop Benchmark

We work in natural units $\hbar = c = 1$ with fine-structure constant $\alpha = e^2/(4\pi)$, physical (on-shell renormalized) charged-particle mass $m$, and constant parallel fields $\mathbf{E} = E\,\hat{\mathbf{z}}$, $\mathbf{B} = B\,\hat{\mathbf{z}}$ with $E, B > 0$. The secular Lorentz invariants are $\mathcal{F} = \frac{1}{2}(B^2 - E^2)$ and $\mathcal{G} = -EB$. Following the problem statement, we set
$$g := \frac{eE}{m^2} > 0, \qquad r := \frac{B}{E} > 0, \qquad h := \frac{eB}{m^2} = r g.$$

### 1.1 Borel Normalization and Dictionary to Literature

For any fixed $r > 0$, the weak-field asymptotic expansions of the one-loop and two-loop effective Lagrangians take the form
$$\frac{\mathcal{L}^{(1)}(g, r)}{m^4} \sim g^4 \sum_{n=0}^{\infty} c_n^{(1)}(r)\, g^{2n}, \qquad \frac{\mathcal{L}^{(2)}(g, r)}{m^4} = \frac{\mathcal{L}^{(2,\mathrm{1PI})}(g, r) + \mathcal{L}^{(2,\mathrm{1PR})}(g, r)}{m^4} \sim \frac{\alpha}{\pi}\, g^4 \sum_{n=0}^{\infty} c_n^{(2)}(r)\, g^{2n}.$$
We adopt the $\lambda = 1$ Borel transform normalization (matching the optimal $\lambda = 1$ transform of Gupta–Thalapillil `arXiv:2512.22775` and Dunne–Harris `arXiv:2101.10409`):
$$\mathcal{B}^{(1)}(t; r) := \sum_{n=0}^{\infty} \frac{c_n^{(1)}(r)}{(2n+1)!}\, t^{2n+1}, \qquad \mathcal{B}^{(2)}(t; r) := \sum_{n=0}^{\infty} \frac{c_n^{(2)}(r)}{(2n+1)!}\, t^{2n+1},$$
so that the Borel–Laplace resummation integrals are
$$\frac{\mathcal{L}^{(1)}(g, r)}{m^4} = g^2 \int_0^{\infty} dt\, e^{-t/g}\, \mathcal{B}^{(1)}(t; r), \qquad \frac{\mathcal{L}^{(2)}(g, r)}{m^4} = \frac{\alpha}{\pi}\, g^2 \int_0^{\infty} dt\, e^{-t/g}\, \mathcal{B}^{(2)}(t; r),$$
where the physical electric-field prescription deforms the contour slightly into the upper half-plane $t \in [0, \infty + i0^+)$ (equivalently $m^2 \to m^2 - i0^+$).

**Dictionary to `arXiv:2512.22775`:** Setting $q = m = 1$, Gupta–Thalapillil expand in $\eta = B = rg$ at fixed $\kappa = \epsilon/\eta = 1/r$ with Borel variable $\zeta = t/r$. Our $(g, r, t)$ is therefore $(\epsilon, 1/\kappa, \kappa\zeta)$, which places the electric singularities at $t_n^E = \pm n\pi$ (independent of $r$) and the magnetic singularities at $t_k^B = \pm i k\pi / r$.

### 1.2 One-Loop Parallel-Field Benchmark

In this normalization, the exact renormalized one-loop Borel transforms for spinor QED and scalar QED are meromorphic odd functions of $t$:
$$\mathcal{B}^{(1)}_{\mathrm{sp}}(t; r) = -\frac{h_{\mathrm{sp}}(t; r)}{8\pi^2 t^3}, \qquad h_{\mathrm{sp}}(t; r) := \frac{r t^2}{\tanh(rt)\tan(t)} - \frac{r^2 - 1}{3} t^2 - 1 = O(t^4),$$
$$\mathcal{B}^{(1)}_{\mathrm{sc}}(t; r) = +\frac{h_{\mathrm{sc}}(t; r)}{16\pi^2 t^3}, \qquad h_{\mathrm{sc}}(t; r) := \frac{r t^2}{\sinh(rt)\sin(t)} + \frac{r^2 - 1}{6} t^2 - 1 = O(t^4).$$
Their only singularities in $\mathbb{C}$ are **simple poles** along the real and imaginary axes:
- **Electric pole family** ($t_n^E = \pm n\pi$, $n \in \mathbb{Z}_{\ge 1}$): as $t \to n\pi$,
  $$\mathcal{B}^{(1)}_{\mathrm{sp}}(t; r) \sim \frac{R_{1,n}^{\mathrm{sp}}(r)}{n\pi - t}, \quad R_{1,n}^{\mathrm{sp}}(r) = \frac{r\coth(n\pi r)}{8\pi^3 n}; \qquad \mathcal{B}^{(1)}_{\mathrm{sc}}(t; r) \sim \frac{R_{1,n}^{\mathrm{sc}}(r)}{n\pi - t}, \quad R_{1,n}^{\mathrm{sc}}(r) = \frac{(-1)^{n-1} r}{16\pi^3 n\sinh(n\pi r)},$$
  where we write $R_1(r) := R_{1,1}(r)$ for the leading $n=1$ residue. Evaluating $\operatorname{Im}\mathcal{L}^{(1)} = \pi m^4 g^2 \sum_{n=1}^\infty R_{1,n}(r) e^{-n\pi/g}$ reproduces the exact parallel-field Schwinger pair-production formulas:
  $$\operatorname{Im}\mathcal{L}^{(1)}_{\mathrm{sp}}(E, B) = \frac{e^2 E B}{8\pi^2}\sum_{n=1}^{\infty}\frac{\coth(n\pi r)}{n}\, e^{-n\pi/g}, \qquad \operatorname{Im}\mathcal{L}^{(1)}_{\mathrm{sc}}(E, B) = \frac{e^2 E B}{16\pi^2}\sum_{n=1}^{\infty}\frac{(-1)^{n-1}}{n\sinh(n\pi r)}\, e^{-n\pi/g}.$$
- **Magnetic pole family** ($t_k^B = \pm i k\pi/r$, $k \in \mathbb{Z}_{\ge 1}$): related to the electric poles by exact electric–magnetic duality $\mathcal{B}^{(1)}(t; r) = -i r^3 \mathcal{B}^{(1)}(i r t; 1/r)$.
- Because $\mathcal{B}^{(1)}(t; r)$ is meromorphic with simple poles only, there are **no** branch cuts, **no** perturbative fluctuation series around the instantons, and **all** iterated alien derivatives vanish identically: $\Delta_{\omega_2}\Delta_{\omega_1}\mathcal{L}^{(1)} \equiv 0$.

---

## 2. Exact Closed-Form Two-Loop Borel Transforms and Duality (Theorem 1)

### 2.1 Exact 1PI Borel Transform from Körs–Schmidt / Ritus

In the worldline representation of Körs–Schmidt (`hep-th/9803144`, Eqs. (41) and (58))—which is algebraically equivalent to Ritus's on-shell renormalized double proper-time integral (`hep-th/0406216`, Eqs. (4.30)–(4.31) and (4.49)–(4.50); `arXiv:1612.07251`, Eq. (B13)) after integrating out the internal photon proper time $\bar{T} \in (0, \infty)$—we substitute the dimensionless total proper time $t = eET$ (so $m^2 T = t/g$, $v = eBT = rt$, and $w = i eET = it$). Define the symmetric proper-time Green's functions for $u \in (0, 1)$, $G := u(1-u)$, and $\dot{g} := 1 - 2u$:
$$G_B(t, u) := \frac{\sinh(rt u)\sinh(rt(1-u))}{rt\sinh(rt)}, \qquad G_E(t, u) := \frac{\sin(tu)\sin(t(1-u))}{t\sin(t)},$$
$$\dot{g}_B(t, u) := \frac{\sinh(rt\dot{g})}{\sinh(rt)}, \qquad \dot{g}_E(t, u) := \frac{\sin(t\dot{g})}{\sin(t)},$$
$$c_{B0}(t) := rt\coth(rt), \quad c_{Bg}(t, u) := \frac{rt\cosh(rt\dot{g})}{\sinh(rt)}, \quad c_{E0}(t) := t\cot(t), \quad c_{Eg}(t, u) := \frac{t\cos(t\dot{g})}{\sin(t)}.$$
The elementary $\bar{T}$-integrals are
$$I_{11}(G_B, G_E) = \int_0^\infty \frac{d\bar{T}}{(\bar{T}+G_B)(\bar{T}+G_E)} = \frac{\ln(G_E/G_B)}{G_E - G_B},$$
$$I_{21}(G_B, G_E) = \int_0^\infty \frac{d\bar{T}}{(\bar{T}+G_B)^2(\bar{T}+G_E)} = \frac{G_E - G_B - G_B\ln(G_E/G_B)}{G_B(G_E - G_B)^2},$$
$$I_{12}(G_B, G_E) = \int_0^\infty \frac{d\bar{T}}{(\bar{T}+G_B)(\bar{T}+G_E)^2} = \frac{-(G_E - G_B) + G_E\ln(G_E/G_B)}{G_E(G_E - G_B)^2}.$$
Note that $I_{11}, I_{21}, I_{12}$ are completely analytic across the coincidence locus $G_E = G_B \neq 0$ on the principal branch of $\ln(G_E/G_B)$.

Using $\frac{\alpha}{(4\pi)^3} = \frac{\alpha}{\pi}\frac{1}{64\pi^2}$, the renormalized two-loop 1PI Lagrangians read:
$$\frac{\mathcal{L}^{(2,\mathrm{1PI})}_{\mathrm{sc}}(g, r)}{m^4} = \frac{\alpha}{64\pi^3}\left\{ -\frac{g^2}{2}\int_0^\infty \frac{dt}{t^3}\, e^{-t/g}\,\Phi_{\mathrm{sc}}(t; r) + g\int_0^\infty \frac{dt}{t^2}\, e^{-t/g}\, h_{\mathrm{sc}}(t; r)\left[\frac{9}{2} - 3\bigl(\ln(t/g) + \gamma\bigr) + \frac{3g}{t}\right] \right\},$$
$$\frac{\mathcal{L}^{(2,\mathrm{1PI})}_{\mathrm{sp}}(g, r)}{m^4} = \frac{\alpha}{64\pi^3}\left\{ g^2\int_0^\infty \frac{dt}{t^3}\, e^{-t/g}\,\Phi_{\mathrm{sp}}(t; r) + g\int_0^\infty \frac{dt}{t^2}\, e^{-t/g}\, h_{\mathrm{sp}}(t; r)\left[-18 + 12\bigl(\ln(t/g) + \gamma\bigr) - \frac{12g}{t}\right] \right\},$$
where $\Phi_{\mathrm{sc}}(t; r) = \int_0^1 du\,\bigl[K_{\mathrm{sc}} - K_{02,\mathrm{sc}} - f_{\mathrm{sc}}(t)/G\bigr]$ and $\Phi_{\mathrm{sp}}(t; r) = \int_0^1 du\,\bigl[L_{\mathrm{sp}} - L_{02,\mathrm{sp}} - g_{\mathrm{sp}}(t)/G\bigr]$ with:
$$D_{\mathrm{sc}}(t; r) := \frac{rt}{\sinh(rt)}\frac{t}{\sin(t)}, \qquad D_{\mathrm{sp}}(t; r) := c_{B0}(t) c_{E0}(t),$$
$$K_{\mathrm{sc}} = D_{\mathrm{sc}}\left[-3(c_{Bg} + c_{Eg})I_{11} + \Bigl(\tfrac{1}{2}(\dot{g}_B\dot{g}_E - \dot{g}_B^2) - 4r^2 t^2 G_B^2\Bigr)I_{21} + \Bigl(\tfrac{1}{2}(\dot{g}_B\dot{g}_E - \dot{g}_E^2) + 4t^2 G_E^2\Bigr)I_{12}\right],$$
$$K_{02,\mathrm{sc}} = -\frac{6}{G} + 3(r^2 - 1)t^2, \qquad f_{\mathrm{sc}}(t; r) = 6 - 3 D_{\mathrm{sc}}\bigl(c_{B0}(t) + c_{E0}(t)\bigr) = 3 t^3 F_{\mathrm{sc}}(t; r),$$
$$L_{\mathrm{sp}} = \Bigl[D_{\mathrm{sp}}\bigl(\dot{g}_B^2 + 2\dot{g}_B\dot{g}_E - 4r^2 t^2 G_B^2 + 1\bigr) - 2 c_{Bg} c_{E0} - 2 c_{Bg} c_{Eg}\Bigr] I_{21} + \Bigl[D_{\mathrm{sp}}\bigl(\dot{g}_E^2 + 2\dot{g}_B\dot{g}_E + 4 t^2 G_E^2 + 1\bigr) - 2 c_{B0} c_{Eg} - 2 c_{Bg} c_{Eg}\Bigr] I_{12},$$
$$L_{02,\mathrm{sp}} = -\frac{12}{G} + 2(r^2 - 1)t^2, \qquad g_{\mathrm{sp}}(t; r) = 12 - 6\left[\frac{r^2 t^2}{\sinh^2(rt)} c_{E0}(t) + c_{B0}(t)\frac{t^2}{\sin^2(t)}\right] = 6 t^3 F_{\mathrm{sp}}(t; r).$$
Here we have eliminated all spurious half-integer poles at $\cos t = 0$ and $\cosh(rt) = 0$ via the exact identities $D_{\mathrm{sp}} f_E = c_{B0} c_{Eg}$, $D_{\mathrm{sp}} f_B = c_{Bg} c_{E0}$, $D_{\mathrm{sp}} f_B f_E = c_{Bg} c_{Eg}$, and $c_{E0}(\cot t + \tan t) = t/\sin^2 t$, and introduced the exact total derivatives
$$F_{\mathrm{sc}}(t; r) := \frac{d}{dt}\!\left(\frac{h_{\mathrm{sc}}(t; r)}{t^2}\right) = \frac{f_{\mathrm{sc}}(t; r)}{3 t^3}, \qquad F_{\mathrm{sp}}(t; r) := \frac{d}{dt}\!\left(\frac{h_{\mathrm{sp}}(t; r)}{t^2}\right) = \frac{g_{\mathrm{sp}}(t; r)}{6 t^3}.$$

**Exact Borel-Laplace Inversion Lemma:** For any function $u(t)$ analytic at $t = 0$ with $u(t) = O(t^2)$ and sub-exponential growth along the integration ray, define the harmonic integral operator
$$\mathcal{H}[F](t) := \int_0^1 \frac{F(t) - F(x t)}{1 - x}\, dx = \int_0^t \frac{F(t) - F(w)}{t - w}\, dw.$$
Then:
1. $g \int_0^\infty dt\, e^{-t/g}\, u(t) = g^2 \int_0^\infty dt\, e^{-t/g}\, u'(t)$ (integration by parts using $\frac{1}{g} e^{-t/g} = -\partial_t e^{-t/g}$).
2. $g \int_0^\infty dt\, e^{-t/g}\, u(t)\bigl(\ln(t/g) + \gamma\bigr) = g^2 \int_0^\infty dt\, e^{-t/g}\left[\frac{u(t)}{t} + \mathcal{H}[u'](t)\right]$.

*Proof of (2):* Use $\frac{1}{g} e^{-t/g}(\ln(t/g) + \gamma) = -\partial_t[e^{-t/g}(\ln(t/g)+\gamma)] + \frac{1}{t} e^{-t/g}$. Integrating by parts (all boundary terms vanish since $u(t) = O(t^2)$) gives $\int_0^\infty dt\, e^{-t/g}\bigl[\frac{u(t)}{t} + u'(t)(\ln(t/g)+\gamma)\bigr]$. For every monomial $F(t) = t^k$ ($k \ge 1$), $\int_0^\infty dt\, e^{-t/g} t^k (\ln(t/g)+\gamma) = g^{k+1} k! (\psi(k+1)+\gamma) = g^{k+1} k! H_k$, while $\mathcal{H}[t^k] = t^k \int_0^1 \frac{1 - x^k}{1 - x}\, dx = t^k H_k$, whose Laplace transform is identically $g^{k+1} k! H_k$. Linearity and analytic continuation complete the proof. $\square$

Applying the Lemma to $u(t) = h(t; r)/t^2$ (so $u'(t) = F(t; r)$), the $\frac{h(t)}{t^3}$ terms from $(\ln(t/g)+\gamma)$ and from $g/t$ **cancel identically** in both scalar QED ($-3 + 3 = 0$) and spinor QED ($+12 - 12 = 0$), yielding:

**Theorem 1 (Exact Closed-Form Two-Loop Borel Transforms & Duality).** *For all $r \ge 0$ and all $t$ in the principal cut plane $\Omega_r = \mathbb{C} \setminus \bigl((-\infty,-\pi]\cup[\pi,\infty)\cup(-i\infty,-i\pi/r]\cup[i\pi/r,i\infty)\bigr)$, the exact two-loop 1PI Borel transforms are given by*
$$\mathcal{B}^{(2,\mathrm{1PI})}_{\mathrm{sc}}(t; r) = \frac{1}{64\pi^2}\left\{\frac{9}{2} F_{\mathrm{sc}}(t; r) - \frac{\Phi_{\mathrm{sc}}(t; r)}{2 t^3} - 3\,\mathcal{H}[F_{\mathrm{sc}}(\cdot; r)](t)\right\},$$
$$\mathcal{B}^{(2,\mathrm{1PI})}_{\mathrm{sp}}(t; r) = \frac{1}{64\pi^2}\left\{-18 F_{\mathrm{sp}}(t; r) + \frac{\Phi_{\mathrm{sp}}(t; r)}{t^3} + 12\,\mathcal{H}[F_{\mathrm{sp}}(\cdot; r)](t)\right\}.$$
*For the two-loop 1PR contribution, the Gies–Karbstein identity (`arXiv:1612.07251`, Eq. (17))*
$$\mathcal{L}^{(2,\mathrm{1PR})}(E, B) = \frac{1}{2}\mathcal{F}\Bigl[(\partial_{\mathcal{F}}\mathcal{L}^{(1)})^2 - (\partial_{\mathcal{G}}\mathcal{L}^{(1)})^2\Bigr] + \mathcal{G}(\partial_{\mathcal{F}}\mathcal{L}^{(1)})(\partial_{\mathcal{G}}\mathcal{L}^{(1)}) = \frac{1}{4}\Bigl[(\partial_B\mathcal{L}^{(1)})^2 - (\partial_E\mathcal{L}^{(1)})^2\Bigr]$$
*(holding identically for both spinor and scalar QED) yields the exact Borel convolution*
$$\mathcal{B}^{(2,\mathrm{1PR})}(t; r) = \pi^2 \int_0^t du\, \Bigl[b_B(u; r)\, b_B(t - u; r) - b_E(u; r)\, b_E(t - u; r)\Bigr],$$
*where $b_E(t; r) := c_{\mathrm{loop}} t^{-2} \partial_x H(t, rt)$ and $b_B(t; r) := c_{\mathrm{loop}} t^{-2} \partial_y H(t, rt)$ are the meromorphic Borel transforms of $\partial_g(\mathcal{L}^{(1)}/m^4) = g\int_0^\infty dt\,e^{-t/g} b_E(t; r)$ and $\partial_h(\mathcal{L}^{(1)}/m^4) = g\int_0^\infty dt\,e^{-t/g} b_B(t; r)$ ($c_{\mathrm{sp}} = -\frac{1}{8\pi^2}$, $c_{\mathrm{sc}} = +\frac{1}{16\pi^2}$). Finally, because $\mathcal{L}^{(2)}(E, B)$ depends only on $\mathcal{F} = \frac{1}{2}(B^2 - E^2)$ and $\mathcal{G}^2 = E^2 B^2$, it satisfies $\mathcal{L}^{(2)}(g, r) = \mathcal{L}^{(2)}(i r g, 1/r)$, which translates in the Borel plane into the exact electric–magnetic duality identity for both 1PI and 1PR:*
$$\mathcal{B}^{(2)}(t; r) = -i r^3\, \mathcal{B}^{(2)}(i r t; 1/r), \qquad c_n^{(2)}(r) = (-1)^n r^{2n+4} c_n^{(2)}(1/r).$$

*Verification:* In `verify_all.py` (Tests 1, 2, 6), the exact rational weak-field expansion of the above representations matches 10/10 pure-$B$ spinor coefficients of Dunne–Harris (`2101.10409`), 5/5 pure-$B$ scalar coefficients of Dunne (`hep-th/0406216`), parallel $E=B$ coefficients of Körs–Schmidt (`hep-th/9803144`), Euclidean self-dual coefficients of Dunne–Schubert (`hep-th/0205004`), and 1PR coefficients of Gies–Karbstein (`1612.07251`) & Gupta–Thalapillil (`2311.05688`). Direct numerical evaluation of $\mathcal{B}^{(2,\mathrm{1PI})}(t; r)$ matches the weak-field Borel Taylor series across $r \in \{0, 1/2, 1, 2\}$ and complex $t$ to $24$–$38$ digits, and duality holds to $< 10^{-47}$.

---

## 3. Exact $n = 1$ Electric and $k = 1$ Magnetic Singularities in 1PI (Theorem 2)

Let $t = \pi - \delta$ with $\delta \to 0^+$. Because $F(t; r) = \frac{d}{dt}(h(t; r)/t^2)$ is a total derivative of a function with a simple pole at $t = \pi$, its Laurent expansion around $t = \pi$ has **zero simple-pole residue**:
$$F_{\mathrm{sc}}(\pi - \delta; r) = \frac{c_{-2}^{\mathrm{sc}}(r)}{\delta^2} + O(1), \quad c_{-2}^{\mathrm{sc}}(r) = +\frac{r}{\sinh(\pi r)}; \qquad F_{\mathrm{sp}}(\pi - \delta; r) = \frac{c_{-2}^{\mathrm{sp}}(r)}{\delta^2} + O(1), \quad c_{-2}^{\mathrm{sp}}(r) = -r\coth(\pi r).$$
Using the exact elementary identity
$$\mathcal{H}\!\left[\frac{1}{(\pi - \cdot)^2}\right](\pi - \delta) = \int_0^{\pi-\delta} \frac{\frac{1}{\delta^2} - \frac{1}{(\pi - w)^2}}{\pi - \delta - w}\, dw = \frac{1 + \ln(\pi/\delta)}{\delta^2} - \frac{1}{\pi\delta},$$
the local $F$ and nonlocal $\mathcal{H}[F]$ terms contribute at order $\delta^{-2}$:
$$\text{Scalar:}\; \frac{r}{64\pi^2\sinh(\pi r)\delta^2}\left[\frac{9}{2} - 3\Bigl(1 + \ln\frac{\pi}{\delta}\Bigr)\right] = \frac{r}{64\pi^2\sinh(\pi r)\delta^2}\left[\frac{3}{2} - 3\ln\frac{\pi}{\delta}\right],$$
$$\text{Spinor:}\; \frac{r\coth(\pi r)}{64\pi^2\delta^2}\left[18 - 12\Bigl(1 + \ln\frac{\pi}{\delta}\Bigr)\right] = \frac{r\coth(\pi r)}{64\pi^2\delta^2}\left[6 - 12\ln\frac{\pi}{\delta}\right].$$

### 3.1 Matched Asymptotic Analysis: Exact Cancellation of $\delta^{-2}\ln\delta$, $\delta^{-2}$, and $\delta^{-1}\ln\delta$

By $u \leftrightarrow 1 - u$ symmetry, $\Phi(t; r) = 2\int_0^{1/2} du\,[\cdots]$. As $\delta = \pi - t \to 0^+$, the $u$-integral splits into two regions separated at an intermediate matching scale $u_0 = (\delta/\pi) Y$ with $\delta \ll u_0 \ll 1$ ($Y \to \infty$):

1. **Inner boundary layer ($u = \frac{\delta}{\pi} y$, $y \in (0, Y)$):** Here $G_B = \frac{\delta}{\pi} y(1 + O(\delta))$ and $G_E = \frac{\delta}{\pi} y(1 + y)(1 + O(\delta))$, so $G_E/G_B \to 1 + y$, $G_E - G_B \to \frac{\delta}{\pi} y^2$, $\dot{g}_E \to 1 + 2y$, $\dot{g}_B \to 1$, and $c_{E0}, c_{Eg} \to -\pi/\delta$. Substituting into $I_{11}, I_{21}, I_{12}$ yields exact elementary integrands at $O(\delta^{-2})$:
   - *Scalar:*
     $$I_{\mathrm{in}}^{\mathrm{sc}}(Y) = -\frac{r}{64\pi^2\sinh(\pi r)\delta^2}\int_0^Y \left[\frac{\ln(1+y)}{y^2} - \frac{2\ln(1+y)}{y^3} + \frac{2}{y^2} - \frac{2}{y} - \frac{1}{1+y}\right] dy.$$
     The exact antiderivative is $A_{\mathrm{sc}}(y) = \frac{\ln(1+y)}{y^2} - \frac{\ln(1+y)}{y} - \frac{1}{y} - 3\ln(1+y)$, with $\lim_{y\to 0^+} A_{\mathrm{sc}}(y) = -\frac{3}{2}$ and $A_{\mathrm{sc}}(Y) = -3\ln Y + O(Y^{-1}\ln Y)$. Thus
     $$I_{\mathrm{in}}^{\mathrm{sc}}(Y) = \frac{r}{64\pi^2\sinh(\pi r)\delta^2}\left(3\ln Y - \frac{3}{2}\right) + O(\delta^{-2} Y^{-1}\ln Y).$$
   - *Spinor:* With $t_{21}/D_{\mathrm{sp}} \to 4y$ and $t_{12}/D_{\mathrm{sp}} \to 4y(2 + y)$, the leading inner integrand is
     $$I_{\mathrm{in}}^{\mathrm{sp}}(Y) = \frac{r\coth(\pi r)}{32\pi^2\delta^2}\int_0^Y \left[\frac{6}{y} - 4y\frac{y - \ln(1+y)}{y^4} - 4y(2+y)\frac{(1+y)\ln(1+y) - y}{y^4(1+y)}\right] dy = \frac{r\coth(\pi r)}{64\pi^2\delta^2}\left(12\ln Y - 6\right) + O(\delta^{-2} Y^{-1}\ln Y).$$
2. **Outer region ($u \in (u_0, 1/2)$) at $O(\delta^{-2})$ and $O(\delta^{-1})$:** Expanding the outer integrand first as $\delta \to 0^+$ at fixed $u > 0$, then as $u \to 0^+$, the $u^{-1}$ coefficients at orders $\delta^{-2}$ and $\delta^{-1}$ are computed exactly in closed form (verified symbolically in `verify_all.py` Test 3):
   - At $O(\delta^{-2} u^{-1})$: $+\frac{3 r}{64\pi^2\sinh(\pi r)}$ (scalar) and $+\frac{3 r\coth(\pi r)}{16\pi^2}$ (spinor). Integrating $\int_{u_0}^{1/2} \frac{du}{u(1-u)} = \ln(1/u_0) = \ln(\pi/\delta) - \ln Y$ cancels $\ln Y$ identically against $I_{\mathrm{in}}(Y)$ and produces $\frac{r}{64\pi^2\sinh(\pi r)\delta^2}(3\ln\frac{\pi}{\delta} - \frac{3}{2})$ (scalar) and $\frac{r\coth(\pi r)}{64\pi^2\delta^2}(12\ln\frac{\pi}{\delta} - 6)$ (spinor), which **cancel identically** against the local $F + \mathcal{H}[F]$ terms!
   - At $O(\delta^{-1} u^{-1})$: the coefficient vanishes **identically** for both scalar and spinor QED for all $r > 0$, proving the complete absence of $\delta^{-1}\ln\delta$ singularities.

### 3.2 Exact Double-Logarithmic Coefficient $A_2(r)$ and Simple-Pole Residue $R_2(r)$

Carrying the exact bivariate outer-overlap Laurent expansion ($\delta \to 0^+$ first, then $u \to 0^+$) to order $\delta^0 u^{-1}$ (verified symbolically in `verify_all.py` Test 3), the entire $O(\delta^0 u^{-1})$ overlap integrand simplifies to:
$$\mathcal{I}_{\mathrm{sc}}^{(0,-1)}(u; \delta) = \frac{r(1 + r^2)}{12\pi^2\sinh(\pi r)}\,\frac{\ln(\delta/(\pi u))}{u} + \frac{r(31 r^2 + 23)}{384\pi^2\sinh(\pi r)}\,\frac{1}{u},$$
$$\mathcal{I}_{\mathrm{sp}}^{(0,-1)}(u; \delta) = \frac{r(1 + r^2)\coth(\pi r)}{6\pi^2}\,\frac{\ln(\delta/(\pi u))}{u} + \frac{r(19 r^2 + 5)\coth(\pi r)}{48\pi^2}\,\frac{1}{u}.$$
Because $\ln\delta$ and $\ln(\pi u)$ combine exclusively into $\ln(\delta/(\pi u))$, integrating over the overlap interval $u \in [(\delta/\pi) Y, 1/2]$ yields
$$\int_{(\delta/\pi) Y}^{1/2} \frac{\ln(\delta/(\pi u))}{u}\, du = -\frac{1}{2}\ln^2\delta + O(\ln\delta).$$
Since $\mathcal{H}[F]$ contributes only a single logarithm at $O(\delta^0)$ and the inner integral at fixed $Y$ produces no $\ln^2\delta$ term, the exact double-logarithmic coefficient is rigorously determined for all $r \ge 0$:

**Theorem 2 (Exact $n=1$ Electric and $k=1$ Magnetic Singularities of $\mathcal{B}^{(2,\mathrm{1PI})}$).** *For arbitrary $r = B/E \ge 0$, as $t \to \pi^-$ ($\delta = \pi - t \to 0^+$),*
$$\mathcal{B}^{(2,\mathrm{1PI})}(t; r) = \frac{R_2(r)}{\pi - t} + A_2(r)\ln^2(\pi - t) + A_1(r)\ln(\pi - t) + O(1),$$
*where (with $r \to 0^+$ taken smoothly):*
- **Spinor QED:**
  $$R_2^{\mathrm{sp}}(r) = \frac{r\coth(\pi r)}{8\pi} + \frac{r^2}{16\pi^2} = \pi^2 R_1^{\mathrm{sp}}(r) + \frac{r^2}{16\pi^2}, \qquad A_2^{\mathrm{sp}}(r) = -\frac{r(1+r^2)\coth(\pi r)}{12\pi^2} = -\frac{2}{3}(1+r^2)\pi R_1^{\mathrm{sp}}(r).$$
- **Scalar QED:**
  $$R_2^{\mathrm{sc}}(r) = \frac{r}{16\pi\sinh(\pi r)} = \pi^2 R_1^{\mathrm{sc}}(r), \qquad A_2^{\mathrm{sc}}(r) = -\frac{r(1+r^2)}{24\pi^2\sinh(\pi r)} = -\frac{2}{3}(1+r^2)\pi R_1^{\mathrm{sc}}(r).$$
*The single-logarithm coefficient $A_1(r)$ is finite and uniquely fixed by the $s \to 0^+$ limit of the exact Borel cut discontinuity $\frac{1}{2i}\operatorname{Disc}_{[\pi,2\pi]}\mathcal{B}^{(2,\mathrm{1PI})}(\pi+s; r) = -2\pi A_2(r)\ln s - \pi A_1(r) + O(s\ln s)$ (e.g., $A_1^{\mathrm{sp}}(0) \approx -0.0019341$, $A_1^{\mathrm{sp}}(1) \approx -0.049805$, $A_1^{\mathrm{sc}}(0) \approx -0.0012190$, $A_1^{\mathrm{sc}}(1) \approx -0.0018741$). By exact electric–magnetic duality $\mathcal{B}^{(2)}(t; r) = -i r^3 \mathcal{B}^{(2)}(i r t; 1/r)$, the leading magnetic singularity at $t = \pm i\pi/r$ has the identical pole + double-log + log structure:*
$$\mathcal{B}^{(2,\mathrm{1PI})}(t; r) = \frac{r^2 R_2(1/r)}{\frac{i\pi}{r} - t} - i r^3 A_2(1/r)\ln^2\!\left(\frac{i\pi}{r} - t\right) + \tilde{A}_1^B(r)\ln\!\left(\frac{i\pi}{r} - t\right) + O(1),$$
*where in spinor QED the dual magnetic residue is $r^2 R_2^{\mathrm{sp}}(1/r) = \frac{r\coth(\pi/r)}{8\pi} + \frac{1}{16\pi^2}$.*

### 3.3 Physical Interpretation and Resolution of the One-Field Benchmark

Evaluating the lateral Borel–Laplace integral $\operatorname{Im}\left[\frac{\alpha}{\pi} m^4 g^2 \int_0^{\infty+i0^+} dt\, e^{-t/g}\mathcal{B}^{(2,\mathrm{1PI})}(t; r)\right]$ using $\operatorname{Im}[\ln^2(\pi - t - i0^+)] = -2\pi\ln(t-\pi)\Theta(t-\pi)$ and $\int_0^\infty ds\, e^{-s/g}\ln s = g(\ln g - \gamma)$ gives the exact $n=1$ non-perturbative imaginary part:
$$\operatorname{Im}\mathcal{L}^{(2,\mathrm{1PI})}_{\mathrm{sp}}(E, B)\Big|_{n=1} = \frac{e^2 E B}{8\pi^2}\coth(\pi r)\, e^{-\pi/g}\left[\alpha\pi + \frac{\alpha r}{2\coth(\pi r)} - \frac{4\alpha}{3}(1+r^2)\, g\ln\!\left(\frac{1}{g}\right) + \alpha\, d_{1}^{\mathrm{sp}}(r)\, g + O(g^2\ln^2 g)\right],$$
$$\operatorname{Im}\mathcal{L}^{(2,\mathrm{1PI})}_{\mathrm{sc}}(E, B)\Big|_{n=1} = \frac{e^2 E B}{16\pi^2\sinh(\pi r)}\, e^{-\pi/g}\left[\alpha\pi - \frac{4\alpha}{3}(1+r^2)\, g\ln\!\left(\frac{1}{g}\right) + \alpha\, d_{1}^{\mathrm{sc}}(r)\, g + O(g^2\ln^2 g)\right],$$
where $d_1(r) = -\frac{4}{3}(1+r^2)\gamma - \frac{A_1(r)}{\pi R_1(r)}$. Three physical features stand out:

1. **Spin-Dependent Anomalous Magnetic Moment Shift:** Expanding $\coth(\pi r) = 1 + 2\sum_{j=1}^\infty e^{-2j\pi r}$, the lowest Landau level ($j = 0$) of a Dirac fermion has a single spin polarization whose effective mass squared shifts by $\delta m^2_{\mathrm{LLL}} = -\frac{\alpha}{2\pi} eB$ from the Schwinger anomalous magnetic moment $a_e = \frac{\alpha}{2\pi}$. Expanding $\exp(-\pi(m^2 - \frac{\alpha}{2\pi} eB)/(eE)) = e^{-\pi/g}(1 + \frac{\alpha}{2} r + \dots)$ multiplies the LLL Schwinger rate $\frac{e^2 E B}{8\pi^2} e^{-\pi/g}$ by $\frac{\alpha}{2} r$, producing **precisely** $+\frac{\alpha}{16\pi^2}(eB)^2 e^{-\pi/g}$, i.e., $+\frac{r^2}{16\pi^2}$ in $R_2^{\mathrm{sp}}(r)$! Excited Landau levels ($j \ge 1$) carry both spin polarizations ($\pm\frac{\alpha}{2\pi} eB$), so their linear $O(\alpha)$ anomalous-moment shifts cancel identically; spin-$0$ scalar QED has zero shift.
2. **Universal Soft-Photon Larmor Logarithm:** The leading fluctuation term $-\frac{4\alpha}{3}(1+r^2) g\ln(1/g)$ is identical for spin-$1/2$ and spin-$0$ matter, corresponding to the universal $O(\alpha)$ radiative mass-shift logarithm $\delta m^2/m^2 \sim +\frac{4\alpha}{3\pi} (1+r^2) g^2 \ln(1/g)$ governed by the classical Larmor acceleration invariant $e^2(E^2 + B^2)/m^4$.
3. **Exact Resolution of the Pure-Field ($r \to 0^+$) Benchmark (`arXiv:2101.10409`):** Taking $r \to 0^+$, the Darboux expansion of $\frac{R_2(0)}{\pi - t} + A_2(0)\ln^2(\pi - t) + A_1(0)\ln(\pi - t)$ gives the exact large-$n$ asymptotics of the pure-magnetic/pure-electric two-loop weak-field coefficients:
   $$\frac{c_n^{(2,\mathrm{1PI})}(0) - c_{n,\mathrm{lead}}^{(2)}(0)}{c_{n,\mathrm{lead}}^{(2)}(0)} = -\frac{4}{3}\,\frac{\ln(2n) + \gamma}{2n + 1} - \frac{\pi\bigl(A_1(0) + 2\ln(\pi) A_2(0)\bigr)}{R_2(0)(2n + 1)} + O\!\left(\frac{\ln^2 n}{n^2}\right).$$
   Over the finite perturbative window $n \in [10, 50]$ analyzed numerically by Dunne–Harris (`arXiv:2101.10409`, Eq. (33)), the local logarithmic slope of $\frac{\ln(2n)}{2n}$ is $\frac{d\ln(\ln x / x)}{d\ln x}\big|_{x=50} = -1 + \frac{1}{\ln 50} \approx -0.744 \approx -\frac{3}{4}$, explaining why an empirical power-law fit favored $\Gamma(2n + 5/4) / \Gamma(2n+2) \sim (2n)^{-3/4}$ while the true analytic singularity at $t = \pi$ is $\ln^2(\pi - t)$ (producing $g\ln(1/g)$, not $g^{3/4}$). In `verify_all.py` (Test 8), this exact pole + $\ln^2$ + $\ln$ Darboux formula reduces the $n=30$ relative error by $40\times$ at $r=0$ (from $7.7\%$ to $0.19\%$) and by $8\times$–$20\times$ across $r = 1/2, 1$.

---

## 4. Exact Multi-Instanton Branch Points ($n \ge 2$, $k \ge 2$) in 1PI (Theorem 3)

For any integer $n \ge 2$, set $t = n\pi - \delta$ ($\delta \to 0^+$). While $\sin(t) = (-1)^{n-1}\delta + O(\delta^3)$ vanishes globally, $G_E(t, u) = \frac{\sin(tu)\sin(t(1-u))}{t\sin t}$ develops **$n - 1$ internal pinch layers** centered at $u = \frac{\ell}{n} \in (0, 1)$ ($\ell = 1, \dots, n - 1$), where both $\sin(tu)$ and $\sin(t(1-u))$ vanish simultaneously. Setting $u = \frac{\ell}{n} + \sqrt{\frac{\delta}{n\pi}}\, w$ ($w \in (-\infty, \infty)$):
- $\sin(tu) \approx (-1)^\ell \sqrt{n\pi\delta}\, w$, $\;\sin(t(1-u)) \approx (-1)^{n-\ell-1}\sqrt{n\pi\delta}\, w$, so
  $$G_E(t, u) = w^2 + O(\sqrt{\delta}), \qquad G_B(t, u) = G_{B, n, \ell}(r) + O(\sqrt{\delta}), \qquad G_{B, n, \ell}(r) := \frac{\sinh(\ell\pi r)\sinh((n-\ell)\pi r)}{r n\pi\sinh(n\pi r)} > 0.$$
- Furthermore, $\dot{g}_E = \frac{\sin(t(1-2u))}{\sin t} = -\frac{2\sqrt{n\pi}\, w}{\sqrt{\delta}} + O(1)$ and $c_{Eg} = \frac{t\cos(t(1-2u))}{\sin t} = -\frac{n\pi}{\delta} + O(1)$.

Thus in each pinch layer $du = \sqrt{\frac{\delta}{n\pi}}\, dw$:
1. **Spinor QED:** The dominant $O(\delta^{-2})$ integrand term is $D_{\mathrm{sp}} \dot{g}_E^2 I_{12}(G_B, G_E)$, with $D_{\mathrm{sp}} \sim -\frac{r n^2 \pi^2 \coth(n\pi r)}{\delta}$ and $\dot{g}_E^2 \sim \frac{4 n\pi w^2}{\delta}$. Swapping the $w$ and $\bar{T}$ integrals yields the exact elementary identity (for any $A > 0$):
   $$\int_{-\infty}^{\infty} dw\, w^2 I_{12}(A, w^2) = \int_0^\infty \frac{d\bar{T}}{\bar{T} + A}\int_{-\infty}^{\infty}\frac{w^2\, dw}{(\bar{T} + w^2)^2} = \int_0^\infty \frac{\pi\, d\bar{T}}{2\sqrt{\bar{T}}(\bar{T} + A)} = \frac{\pi^2}{2\sqrt{A}}.$$
   Summing over $\ell = 1, \dots, n-1$, dividing by $64\pi^2 (n\pi)^3$, and substituting $A = G_{B,n,\ell}(r)$ cancels $\sqrt{n\pi}$ identically!
2. **Scalar QED:** Both $-\frac{1}{2}\dot{g}_E^2 I_{12}$ and $-3 c_{Eg} I_{11}$ contribute at $O(\delta^{-2})$. Using $\int_{-\infty}^\infty dw\, I_{11}(A, w^2) = \int_{-\infty}^\infty \frac{\ln(w^2/A)}{w^2 - A}\, dw = \frac{\pi^2}{\sqrt{A}}$, the two contributions combine as $-\frac{1}{2}(4n\pi)\frac{\pi^2}{2\sqrt{A}} + 3(n\pi)\frac{\pi^2}{\sqrt{A}} = +\frac{2n\pi^3}{\sqrt{A}}$ (matching the spinor kernel factor!), multiplied by scalar's $-\frac{1}{2}\cdot\frac{1}{64\pi^2(n\pi)^3} D_{\mathrm{sc}} \sqrt{\frac{\delta}{n\pi}}$ with $D_{\mathrm{sc}} \sim \frac{(-1)^{n-1} r n^2 \pi^2}{\sinh(n\pi r)\delta}$.

**Theorem 3 (Exact Parallel-Field Multi-Instanton Branch Points for $n \ge 2$).** *For every integer $n \ge 2$ and every $r \ge 0$, the leading electric singularity of $\mathcal{B}^{(2,\mathrm{1PI})}(t; r)$ at $t = n\pi$ is an algebraic branch point of order $-3/2$:*
$$\mathcal{B}^{(2,\mathrm{1PI})}(t; r) = \frac{C_n^{(-3/2)}(r)}{(n\pi - t)^{3/2}} + \frac{R_{2,n}(r)}{n\pi - t} + O\bigl((n\pi - t)^{-1/2}\bigr),$$
*with exact closed-form amplitudes*
$$C_{\mathrm{sp}, n}^{(-3/2)}(r) = -\frac{r^{3/2}\coth(n\pi r)\sqrt{\sinh(n\pi r)}}{32}\sum_{\ell=1}^{n-1}\frac{1}{\sqrt{\sinh(\ell\pi r)\sinh((n-\ell)\pi r)}},$$
$$C_{\mathrm{sc}, n}^{(-3/2)}(r) = \frac{(-1)^n r^{3/2}}{64\sqrt{\sinh(n\pi r)}}\sum_{\ell=1}^{n-1}\frac{1}{\sqrt{\sinh(\ell\pi r)\sinh((n-\ell)\pi r)}}.$$
*Using $\operatorname{Im}\int_0^{\infty+i0^+} dt\, e^{-t/g} (n\pi - t)^{-3/2} = 2\sqrt{\pi}\, g^{-1/2} e^{-n\pi/g}$, the leading $n$-instanton imaginary part satisfies the universal spin-independent ratio*
$$\frac{\operatorname{Im}\mathcal{L}^{(2,\mathrm{1PI})}_{n,\mathrm{lead}}(E, B)}{\alpha\pi\,\operatorname{Im}\mathcal{L}^{(1)}_{n}(E, B)} = -n^2\,\frac{c_n^{\mathrm{eff}}(r)}{\sqrt{g}}, \qquad c_n^{\mathrm{eff}}(r) := \frac{\sqrt{\pi r \sinh(n\pi r)}}{2n}\sum_{\ell=1}^{n-1}\frac{1}{\sqrt{\sinh(\ell\pi r)\sinh((n-\ell)\pi r)}}.$$
*Limiting benchmarks:*
- *Pure electric limit ($r \to 0^+$):* $\lim_{r\to 0^+} c_n^{\mathrm{eff}}(r) = c_n = \frac{1}{2\sqrt{n}}\sum_{\ell=1}^{n-1}\frac{1}{\sqrt{\ell(n-\ell)}}$, reproducing the exact Lebedev–Ritus formula (`hep-th/0406216`, Eq. (4.39); `arXiv:2101.10409`, Eq. (8)) for all $n \ge 2$!
- *Strong magnetic ratio ($r = B/E \gg 1$):* $c_n^{\mathrm{eff}}(r) \sim \frac{n-1}{n}\sqrt{\frac{\pi r}{2}}$, reflecting transverse magnetic confinement at the magnetic length $\ell_B = (eB)^{-1/2}$ enhancing like-charge coherent Coulomb repulsion $\sim \alpha/\ell_B = \alpha\sqrt{r}\sqrt{eE}$.
- *Magnetic family ($t_k^B = \pm i k\pi/r$, $k \ge 2$):* Fixed identically by duality $\mathcal{B}^{(2)}(t; r) = -i r^3 \mathcal{B}^{(2)}(i r t; 1/r)$, giving algebraic branch points $(i k\pi/r - t)^{-3/2}$ with amplitude $e^{i\pi/4} r^{3/2} C_k^{(-3/2)}(1/r)$.

*Verification:* In `verify_all.py` (Test 5), all 12 benchmark cases ($n \in \{2, 3\}$, spinor & scalar QED, $r \in \{0, 1/2, 1\}$) agree with $C_n^{(-3/2)}(r)$ to relative error $5.8 \times 10^{-5}$ – $1.6 \times 10^{-4}$.

---

## 5. Complete Singularity and Fluctuation Structure of the 1PR Sector (Theorem 4)

From Theorem 1, $\mathcal{B}^{(2,\mathrm{1PR})}(t; r) = \pi^2 \int_0^t du\,[b_B(u; r) b_B(t - u; r) - b_E(u; r) b_E(t - u; r)]$. Differentiating the one-loop proper-time representation shows that $b_E(t; r)$ and $b_B(t; r)$ are meromorphic odd functions of $t$ with Taylor behavior $b_E(t; r) = b_E'(0; r) t + O(t^3)$, $b_B(t; r) = b_B'(0; r) t + O(t^3)$ around $t = 0$, where
$$b_E^{\mathrm{sp}\prime}(0; r) = \frac{1}{\pi^2}\left(\frac{1}{90} + \frac{r^2}{36}\right), \qquad b_E^{\mathrm{sc}\prime}(0; r) = \frac{1}{16\pi^2}\left(\frac{7}{90} - \frac{r^2}{18}\right).$$
Around each electric pole $t = n\pi + \epsilon$ ($n \ge 1$), $b_E$ has a **double pole** plus a simple pole while $b_B$ has only a simple pole:
$$b_E(n\pi + \epsilon; r) = \frac{\alpha_{E,n}(r)}{\epsilon^2} + \frac{\beta_{E,n}(r)}{\epsilon} + O(1), \qquad b_B(n\pi + \epsilon; r) = \frac{\beta_{B,n}(r)}{\epsilon} + O(1),$$
with exact closed-form coefficients:
- *Spinor:* $\alpha_{E,n}^{\mathrm{sp}}(r) = \frac{r\coth(n\pi r)}{8\pi^2}$, $\;\beta_{E,n}^{\mathrm{sp}}(r) = -\frac{r}{8\pi^2}\!\left(\frac{\coth(n\pi r)}{n\pi} + \frac{r}{\sinh^2(n\pi r)}\right)$, $\;\beta_{B,n}^{\mathrm{sp}}(r) = -\frac{1}{8\pi^2 n\pi}\!\left(\coth(n\pi r) - \frac{n\pi r}{\sinh^2(n\pi r)}\right)$.
- *Scalar:* $\alpha_{E,n}^{\mathrm{sc}}(r) = \frac{(-1)^{n-1} r}{16\pi^2\sinh(n\pi r)}$, $\;\beta_{E,n}^{\mathrm{sc}}(r) = -\frac{(-1)^{n-1} r}{16\pi^2}\!\left(\frac{1}{n\pi\sinh(n\pi r)} + \frac{r\cosh(n\pi r)}{\sinh^2(n\pi r)}\right)$, $\;\beta_{B,n}^{\mathrm{sc}}(r) = -\frac{(-1)^{n-1}}{16\pi^2 n\pi\sinh(n\pi r)}\bigl(1 - n\pi r\coth(n\pi r)\bigr)$.

**Theorem 4 (Complete 1PR Singularities and All-Orders Fluctuation Series).**
1. *Leading $n = 1$ electric singularity ($t \to \pi^-$):* Because $b_E(u) = O(u)$ vanishes at $u = 0$, the double pole of $b_E(t-u)$ integrates against $b_E(u) \sim b_E'(0) u$ to a **pure logarithmic branch point** (with zero pole!):
   $$\mathcal{B}^{(2,\mathrm{1PR})}(t; r) = 2\pi^2 \alpha_{E,1}(r)\, b_E'(0; r)\,\ln(\pi - t) + \sum_{m=1}^{\infty} \gamma_m(r)(\pi - t)^m \ln(\pi - t) + \text{analytic}.$$
   In particular, for pure magnetic/electric scalar QED ($r = 0$), $2\pi^2 \alpha_{E,1}^{\mathrm{sc}}(0) b_E^{\mathrm{sc}\prime}(0; 0) = \frac{7}{11520\pi^3}$, which in the normalization of Gupta–Thalapillil (`arXiv:2311.05688`, Eq. (41)) gives the exact large-order constant $\frac{14}{45\pi} = 0.0990297\dots$ (explaining their empirical fit $0.1$).
2. *Higher $n \ge 2$ electric singularities ($t = n\pi \pm i0^+$):* Along the lateral continuation above/below the cut, every partition $n_1 + n_2 = n$ ($n_1, n_2 \ge 1$) pinches the double pole $\alpha_{E, n_1}/(u - n_1\pi)^2$ against $\alpha_{E, n_2}/(t - u - n_2\pi)^2$. Using $\int \frac{du}{(u-a)^2(t-u-b)^2}$ (residue $\frac{2}{(t-a-b)^3}$ at $u=a$), the lateral Borel transform develops **purely imaginary triple poles** plus double/simple poles and logarithmic branch points:
   $$\mathcal{B}^{(2,\mathrm{1PR})}(n\pi + \epsilon \pm i0^+; r) \sim \mp 2\pi^3 i \sum_{\substack{n_1, n_2 \ge 1 \\ n_1 + n_2 = n}} \frac{2\,\alpha_{E, n_1}(r)\,\alpha_{E, n_2}(r)}{\epsilon^3} + O(\epsilon^{-2}, \epsilon^{-1}, \ln\epsilon).$$
3. *Exact all-orders 1PR trans-series on the physical real $g$-axis:* Writing $\mathcal{L}^{(1)} = \mathcal{L}^{(1)}_{\mathrm{pert}} + i \operatorname{Im}\mathcal{L}^{(1)}$ directly in $\mathcal{L}^{(2,\mathrm{1PR})} = \frac{1}{4}[(\partial_B\mathcal{L}^{(1)})^2 - (\partial_E\mathcal{L}^{(1)})^2]$ yields the exact all-orders fluctuation expansion for every $n \ge 1$:
   $$\operatorname{Im}\mathcal{L}^{(2,\mathrm{1PR})}(g, r) = \frac{1}{2}\sum_{n=1}^{\infty} \Bigl[(\operatorname{Re}\partial_B\mathcal{L}^{(1)})(\operatorname{Im}\partial_B\mathcal{L}^{(1)})_n - (\operatorname{Re}\partial_E\mathcal{L}^{(1)})(\operatorname{Im}\partial_E\mathcal{L}^{(1)})_n\Bigr],$$
   $$\operatorname{Re}\mathcal{L}^{(2,\mathrm{1PR})}_{\mathrm{non\text{-}pert}}(g, r) = \frac{1}{4}\sum_{n_1, n_2 \ge 1} \Bigl[(\operatorname{Im}\partial_E\mathcal{L}^{(1)})_{n_1}(\operatorname{Im}\partial_E\mathcal{L}^{(1)})_{n_2} - (\operatorname{Im}\partial_B\mathcal{L}^{(1)})_{n_1}(\operatorname{Im}\partial_B\mathcal{L}^{(1)})_{n_2}\Bigr].$$
   Thus the $n=1$ imaginary 1PR sector starts at $O(g^3) e^{-\pi/g}$ (a pure Gevrey-1 asymptotic integer-power series in $g$, strictly subleading to 1PI's $O(g^2) e^{-\pi/g}$), while the $n \ge 2$ real multi-instanton quadratic product scales as $O(g^0) e^{-n\pi/g}$ (corresponding precisely to the imaginary triple pole $\mp i \epsilon^{-3}$ above!). All magnetic singularities at $t = \pm i k\pi/r$ follow identically by duality.

---

## 6. Principal-Sheet Holomorphy vs. Higher-Sheet Mixed $(E, B)$ Actions (Theorem 5)

We now resolve the central structural question of PC-006592: *whether the two-loop Borel transform and trans-series involve actions depending on both $E$ and $B$.*

### 6.1 Strict Holomorphy on the Principal Borel Sheet $\Omega_r$

**Proposition 5.1 (No Mixed Singularities on the Principal Sheet).** *For every $r > 0$, both $\mathcal{B}^{(2,\mathrm{1PI})}(t; r)$ and $\mathcal{B}^{(2,\mathrm{1PR})}(t; r)$ are holomorphic throughout the four-slit cut plane*
$$\Omega_r = \mathbb{C} \setminus \Bigl((-\infty, -\pi] \cup [\pi, +\infty) \cup (-i\infty, -i\pi/r] \cup [i\pi/r, +i\infty)\Bigr).$$

*Proof:*
1. **1PI sector:** The prefactors $F(t; r)$, $D(t; r)$, and $\mathcal{H}[F](t)$ are manifestly holomorphic on $\Omega_r$. In $\Phi(t; r) = \int_0^1 du\,[\cdots]$, the moving singularities in the $u$-plane occur where $G_E(t, u) = 0$ ($u = m\pi/t$ or $1 - m\pi/t$, $m \in \mathbb{Z}_{\neq 0}$) or $G_B(t, u) = 0$ ($u = i k\pi/(rt)$ or $1 - i k\pi/(rt)$, $k \in \mathbb{Z}_{\neq 0}$). For $t \in \Omega_r$:
   - $m\pi/t \in [0, 1] \iff t \in (-\infty, -\pi] \cup [\pi, \infty)$, impossible on $\Omega_r$.
   - $i k\pi/(rt) \in [0, 1] \iff t \in (-i\infty, -i\pi/r] \cup [i\pi/r, i\infty)$, impossible on $\Omega_r$.
   - Consider any mixed collision point $t_{m,k}^+ = m\pi + i k\pi/r$ ($m, k \ge 1$) approached radially along $t = \lambda t_{m,k}^+$ ($\lambda \in (0, 1]$). The two colliding zeros $u_E(\lambda t_{m,k}^+) = \frac{m\pi}{\lambda t_{m,k}^+}$ and $u_B(\lambda t_{m,k}^+) = 1 - \frac{i k\pi/r}{\lambda t_{m,k}^+}$ satisfy
     $$\operatorname{Im} u_E(\lambda t_{m,k}^+) = \operatorname{Im} u_B(\lambda t_{m,k}^+) = -\frac{m k / r}{\lambda(m^2 + k^2/r^2)} < 0 \qquad \forall \lambda \in (0, 1].$$
     Both singularities remain strictly in the **same** (lower) half-plane throughout the radial continuation and collide off the contour $[0, 1]$ without pinching it! By symmetry, the same holds in all four open quadrants. Finally, on the principal branch of $\ln(G_E/G_B)$, $I_{11}, I_{21}, I_{12}$ are regular across $G_E = G_B \neq 0$, and $G_E(t, u), G_B(t, u)$ never vanish on $[0, 1] \times \Omega_r$ (and $\int_0^\infty d\bar{T}$ is unpinched on the star-shaped domain $\Omega_r$). Hence $\mathcal{B}^{(2,\mathrm{1PI})}(t; r)$ is holomorphic on all of $\Omega_r$.
2. **1PR sector:** By Écalle's convolution theorem (directly verified via partial fractions), for any non-collinear poles $a = m\pi \in \mathbb{R}_{>0}$ and $b = i k\pi/r \in i\mathbb{R}_{>0}$,
   $$\int_0^t \frac{du}{(u - a)(t - u - b)} = \frac{\ln(1 - t/a) + \ln(1 - t/b)}{t - (a + b)}.$$
   Along the radial segment $t = \lambda(a + b)$ ($\lambda \in (0, 1]$), $1 - t/a$ stays in the lower half-plane (limiting to $\frac{k}{mr} e^{-i\pi/2}$) while $1 - t/b$ stays in the upper half-plane (limiting to $\frac{mr}{k} e^{+i\pi/2}$), so at $t = a + b$:
   $$\ln(1 - t/a) + \ln(1 - t/b) \longrightarrow \left(\ln\frac{k}{mr} - \frac{i\pi}{2}\right) + \left(\ln\frac{mr}{k} + \frac{i\pi}{2}\right) = 0,$$
   canceling the apparent pole at $t = a + b$ identically on the principal sheet (and similarly for all higher-order pole derivatives $\partial_a^p \partial_b^q$). Thus $\mathcal{B}^{(2,\mathrm{1PR})}(t; r)$ is holomorphic on $\Omega_r$. $\square$

*Numerical Verification:* In `verify_all.py` (Test 7), Cauchy contour integrals around $t_* = \pi + i\pi/r$ ($r = 1$) vanish to $< 10^{-37}$ for 1PI and $< 10^{-39}$ for 1PR (both spinor and scalar QED).

### 6.2 Exact Higher-Sheet Mixed Electric–Magnetic Singularities and Alien Calculus

**Theorem 5 (Necessity of Mixed Actions $S_{m,k}^{\pm}(r) = m\pi \pm i k\pi/r$ in the Two-Loop Trans-Series).** *Upon analytic continuation across the electric cut $[m\pi, \infty)$ onto the second Riemann sheet (equivalently, in the Borel plane of the $m$-instanton fluctuation series $\Phi_m^{(2)}(g; r)$), both $\mathcal{B}^{(2,\mathrm{1PI})}(t; r)$ and $\mathcal{B}^{(2,\mathrm{1PR})}(t; r)$ acquire genuine singularities at the mixed electric–magnetic points*
$$t_{m,k}^{\pm}(r) = m\pi \pm i \frac{k\pi}{r} \qquad (m, k \in \mathbb{Z}_{\ge 1}).$$

*Proof:*
1. **Exact 1PI Cut Discontinuity and Second-Sheet Poles:** For $t \in (\pi, 2\pi)$, the electric zero $u_0(t) = 1 - \pi/t \in (0, 1/2)$ (and symmetrically $1 - u_0 = \pi/t$) crosses the integration contour $[0, 1]$ as $\operatorname{Im} t$ changes sign from $-0^+$ to $+0^+$, while $G_E(t, u) < 0$ on $(1 - \pi/t, \pi/t)$ gives $\operatorname{Disc}[\ln(G_E/G_B)] = +2\pi i$. Computing the exact jump $\operatorname{Disc}_{[\pi, 2\pi]}\mathcal{B}^{(2,\mathrm{1PI})}(t; r) := \mathcal{B}^{(2,\mathrm{1PI})}(t + i0^+; r) - \mathcal{B}^{(2,\mathrm{1PI})}(t - i0^+; r)$ (verified numerically against direct integration to $10^{-5}$ at $\epsilon = 10^{-5}$ in `verify_all.py` Test 7) gives three explicit terms:
   $$\operatorname{Disc}_{[\pi, 2\pi]}\mathcal{B}^{(2,\mathrm{1PI})}(t; r) = \operatorname{Disc}_{\mathcal{H}}(t; r) + \operatorname{Disc}_{\mathrm{res}}(t; r) + \operatorname{Disc}_{\mathrm{cut}}(t; r),$$
   where:
   - $\operatorname{Disc}_{\mathcal{H}}$ comes from the pole of $F(w)$ at $w = \pi$ and equals $\frac{2\pi i c_{-2}}{(t-\pi)^2}$ times $\frac{12}{64\pi^2}$ (spinor) or $\frac{-3}{64\pi^2}$ (scalar)—regular at $t = \pi \pm i k\pi/r$.
   - $\operatorname{Disc}_{\mathrm{cut}}$ is the branch-cut integral over $u \in [1 - \pi/t, 1/2]$ (times $2$), which has only a logarithmic singularity $O(\ln(t - t_{1,k}^{\pm}))$ as $t \to t_{1,k}^{\pm}$ (hence $(t - t_{1,k}^{\pm})\operatorname{Disc}_{\mathrm{cut}} \to 0$).
   - $\operatorname{Disc}_{\mathrm{res}}$ comes from the simple pole $I_{12}(G_B, G_E) \sim \frac{1}{G_B G_E}$ at $u = u_0(t) = 1 - \pi/t$, where $\left.\partial_u G_E\right|_{u = 1 - m\pi/t} = -1$ for every $m \ge 1$ and all $t \in \mathbb{C}$. On the $m$-th cut $[m\pi, \infty)$, the residue is proportional to $\frac{N_{12}(t, 1 - m\pi/t)}{G_B(t, 1 - m\pi/t)}$, where
     $$G_B\!\left(t, 1 - \frac{m\pi}{t}\right) = \frac{\sinh(m\pi r)\sinh\bigl(r(t - m\pi)\bigr)}{rt\sinh(rt)}.$$
     As $t \to t_{m,k}^+ = m\pi + i k\pi/r$ ($k \ge 1$), $\sinh(r(t - m\pi)) = (-1)^k r(t - t_{m,k}^+) + O((t-t_{m,k}^+)^3)$ and $\sinh(r t_{m,k}^+) = (-1)^k \sinh(m\pi r)$, so the signs and $\sinh(m\pi r)$ cancel identically:
     $$G_B\!\left(t, 1 - \frac{m\pi}{t}\right) = \frac{t - t_{m,k}^+}{t_{m,k}^+} + O\bigl((t - t_{m,k}^+)^2\bigr).$$
     At $t = t_{m,k}^+$ and $u = 1 - m\pi/t_{m,k}^+$, we have $\dot{g}_E = -1$ (by symmetry, evaluating at $u = m\pi/t$ gives $\dot{g}_E = +1$, $\dot{g}_B = -1$, $c_{Bg} = c_{B0} = r t_{m,k}^+ \coth(m\pi r)$, $c_{Eg} = c_{E0} = -i t_{m,k}^+ \coth(k\pi/r)$), giving non-zero numerators:
     - *Spinor:* $N_{12}^{\mathrm{sp}} = c_{B0} c_{E0}(1 - 2 + 1) - 4 c_{B0} c_{E0} = -4 c_{B0} c_{E0} = +4 i r (t_{m,k}^+)^2 \coth(m\pi r)\coth(k\pi/r)$.
     - *Scalar:* $N_{12}^{\mathrm{sc}} = D_{\mathrm{sc}}\cdot\frac{1}{2}(-1 - 1) = -D_{\mathrm{sc}} = +\frac{i (-1)^{m+k} r (t_{m,k}^+)^2}{\sinh(m\pi r)\sinh(k\pi/r)}$.
     
     Substituting into $\operatorname{Disc}_{\mathrm{res}}$ (accounting for $\partial_u G_E = -1$ at $u_0 = 1 - m\pi/t$) cancels $(t_{m,k}^+)^3$ identically and yields the exact second-sheet simple-pole residues:
     $$\operatorname{Res}_{t = t_{m,k}^+}\operatorname{Disc}_{[m\pi,\infty)}\mathcal{B}^{(2,\mathrm{1PI})}_{\mathrm{sp}}(t; r) = +\frac{r\coth(m\pi r)\coth(k\pi/r)}{4\pi} \neq 0,$$
     $$\operatorname{Res}_{t = t_{m,k}^+}\operatorname{Disc}_{[m\pi,\infty)}\mathcal{B}^{(2,\mathrm{1PI})}_{\mathrm{sc}}(t; r) = -\frac{(-1)^{m+k} r}{32\pi\sinh(m\pi r)\sinh(k\pi/r)} \neq 0.$$
     (Complex conjugation gives the conjugate poles at $t_{m,k}^- = m\pi - i k\pi/r$.)
2. **Exact 1PR Second-Sheet Mixed Poles:** Encircling $t = a = m\pi$ shifts $\ln(1 - t/a) \to \ln(1 - t/a) + 2\pi i$ while leaving $\ln(1 - t/b)$ unchanged, so the cancellation at $t = a + b = m\pi \pm i k\pi/r$ fails with numerator $2\pi i \neq 0$, producing second-sheet poles of order up to $3$ (from convolving the double pole of $b_E$ at $m\pi$ with the double pole of $b_B$ at $\pm i k\pi/r$, and simple-pole cross-terms). Equivalently, in the trans-series $\mathcal{L}^{(2,\mathrm{1PR})} = \frac{1}{4}[(\partial_B\mathcal{L}^{(1)})^2 - (\partial_E\mathcal{L}^{(1)})^2]$, the fluctuation series multiplying $e^{-m\pi/g}$ literally contains the perturbative series $\partial_E\mathcal{L}^{(1)}$ and $\partial_B\mathcal{L}^{(1)}$, whose Borel singularities at $\pm i k\pi/r$ trigger magnetic Stokes transitions generating $\exp(-(m\pi \pm i k\pi/r)/g)$. $\square$

---

## 7. Complete Two-Loop Resurgent Trans-Series Architecture

Combining Theorems 1–5 yields the complete resurgent trans-series for $\mathcal{L}^{(2)}(g, r) = \mathcal{L}^{(2,\mathrm{1PI})} + \mathcal{L}^{(2,\mathrm{1PR})}$ in both spinor and scalar QED:
$$\frac{\mathcal{L}^{(2)}(g, r)}{m^4} \sim \frac{\alpha}{\pi}\left\{ \Phi_{0,0}^{(2)}(g; r) + \sum_{n=1}^{\infty} \sigma_{E,n}\, e^{-n\pi/g}\,\Phi_{n,0}^{(2)}(g; r) + \sum_{k=1}^{\infty}\sum_{\pm} \sigma_{B,k}^{\pm}\, e^{\mp i k\pi/(rg)}\,\Phi_{0,\pm k}^{(2)}(g; r) + \sum_{m,k=1}^{\infty}\sum_{\pm} \sigma_{m,\pm k}\, e^{-(m\pi \pm i k\pi/r)/g}\,\Phi_{m,\pm k}^{(2)}(g; r) \right\},$$
with the following exact hierarchy:

| Sector | Action $S(r)$ | Leading weak-$g$ scaling in $\mathcal{L}^{(2)}/m^4$ | Fluctuation structure | Appears on principal sheet / $\mathbb{R}_+$? |
|---|---|---|---|---|
| Perturbative $(0,0)$ | $0$ | $\frac{\alpha}{\pi} c_0^{(2)}(r) g^4$ | Gevrey-1 series; large-$n$ driven purely by $t=\pm n\pi, \pm i k\pi/r$ | Yes (both 1PI & 1PR) |
| Electric $n = 1$ | $\pi$ | $\frac{\alpha}{\pi} g^2 e^{-\pi/g} \bigl[\pi R_2(r) + 2\pi A_2(r) g\ln(1/g) + \dots\bigr]$ | 1PI: $g^2 + g^3\ln(1/g) + g^3 + \dots$; 1PR: $O(g^3)$ pure power series | Yes (physical $\operatorname{Im}\mathcal{L}^{(2)}$ on $g>0$) |
| Electric $n \ge 2$ | $n\pi$ | 1PI: $\frac{2\alpha}{\sqrt{\pi}} C_n^{(-3/2)}(r) g^{3/2} e^{-n\pi/g}$; 1PR real: $O(g^0) e^{-n\pi/g}$ | 1PI: $g^{3/2} + g^2 + \dots$; 1PR: $g^0$ (real) + $O(g^2)$ (imag) | Yes (physical $\mathbb{R}_+$) |
| Magnetic $k \ge 1$ | $\pm i k\pi/r$ | Exact dual of electric ($g \to irg$, $r \to 1/r$) | Exact dual of electric ($k=1$: pole + $\ln^2$; $k\ge 2$: $-3/2$ cut) | Principal sheet on $i\mathbb{R}$; Stokes ray at $\arg g = \pm\pi/2$ |
| Mixed $(m, \pm k)$ | $m\pi \pm i k\pi/r$ | 1PI: $O(\frac{\alpha}{\pi} g^2)\, e^{-(m\pi \pm ik\pi/r)/g}$; 1PR: up to $O(g^0)$ | Driven by iterated alien derivatives $\Delta_{\pm ik\pi/r}\Delta_{m\pi}\mathcal{L}^{(2)} \neq 0$ | **No** on principal sheet / $\mathbb{R}_+$; **Yes** on higher Riemann sheets & full Stokes-closed trans-series |

### Summary of Direct Answers to Every Question in PC-006592
1. **Fate of one-loop electric and magnetic pole families:** Every simple pole at $t_n^E = \pm n\pi$ and $t_k^B = \pm i k\pi/r$ is dressed by virtual photon interactions into a branch point. In 1PI, the leading $n=1$ ($k=1$) simple poles survive (with the spinor residue acquiring the exact Schwinger anomalous magnetic moment LLL term $+\frac{r^2}{16\pi^2}$, absent in scalar QED) and gain a universal double-logarithmic branch point $-\frac{2}{3}(1+r^2)\pi R_1(r)\ln^2(\pi-t)$ (plus $\ln(\pi-t)$), while every higher pole ($n, k \ge 2$) is promoted to an algebraic $(n\pi - t)^{-3/2}$ branch point with exact parallel-field Lebedev–Ritus amplitude $C_n^{(-3/2)}(r)$. In 1PR, $n=1$ ($k=1$) softens to a pure logarithmic branch point $\ln(\pi-t)$, while $n, k \ge 2$ develop lateral triple/double/simple poles and logarithmic cuts.
2. **Whether the two-loop trans-series requires actions involving both field strengths:** **No on the principal Borel sheet** (and therefore absent from perturbative large-order growth and from $\operatorname{Im}\mathcal{L}^{(2)}$ on the real $g>0$ axis), **but strictly YES in the full resurgent trans-series** (both 1PI and 1PR, both spinor and scalar QED): the fluctuation series $\Phi_m^{(2)}(g; r)$ around each electric instanton is itself factorially divergent with Borel singularities at $s = \pm i k\pi/r$, corresponding to explicit non-zero second-sheet poles at the mixed electric–magnetic actions $S_{m,k}^{\pm}(r) = m\pi \pm i k\pi/r$ and non-vanishing iterated alien derivatives $\Delta_{\pm ik\pi/r}\Delta_{m\pi}\mathcal{L}^{(2)} \neq 0$.
3. **One-field two-loop benchmarks:** Taking $r \to 0^+$ (pure $E$) and $r \to \infty$ (pure $B$) smoothly recovers all known weak-field coefficients, the exact Lebedev–Ritus $n \ge 2$ branch points $c_n$, the Gupta–Thalapillil scalar 1PR constant $\frac{14}{45\pi}$, and sharpens the Dunne–Harris pure-field $n=1$ branch point to the exact $\ln^2(\pi-t) \leftrightarrow -\frac{4}{3\pi} g\ln(1/g)$ logarithmic singularity.

---

## References (All Primary Sources Opened and Directly Verified)

1. D. Gupta and A. M. Thalapillil, *Resurgence in scalar and spinor QED: The Euler–Heisenberg Lagrangian in parallel field backgrounds*, Eur. Phys. J. C 86, 750 (2026), arXiv:2512.22775.
2. G. V. Dunne and Z. Harris, *On the higher loop Euler–Heisenberg trans-series structure*, Phys. Rev. D 103, 065015 (2021), arXiv:2101.10409.
3. D. Gupta and A. M. Thalapillil, *Resurgence in the scalar quantum electrodynamics Euler–Heisenberg Lagrangian*, Eur. Phys. J. C 85, 307 (2025), arXiv:2311.05688.
4. B. Körs and M. G. Schmidt, *The effective two-loop Euler–Heisenberg action for scalar and spinor QED in a general constant background field*, Eur. Phys. J. C 6, 175 (1999), hep-th/9803144.
5. H. Gies and F. Karbstein, *An addendum to the Heisenberg–Euler effective action beyond one loop*, JHEP 03 (2017) 108, arXiv:1612.07251.
6. G. V. Dunne, *Heisenberg–Euler effective Lagrangians: Basics and extensions*, in *From Fields to Strings: Circumnavigating Theoretical Physics*, Vol. I, World Scientific (2005), pp. 445–522, hep-th/0406216.
7. G. V. Dunne and C. Schubert, *Two-loop self-dual Euler–Heisenberg Lagrangians (I): Real part and helicity amplitudes*, JHEP 08 (2002) 053, hep-th/0205004; *(II): Imaginary part and Borel analysis*, JHEP 06 (2002) 042, hep-th/0205005.
