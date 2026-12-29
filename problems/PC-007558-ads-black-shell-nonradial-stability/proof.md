# Nonradial Dynamical Stability of Spherical AdS Black Shells (PC-007558)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons `PC-007558` (*Nonradial dynamical stability of spherical AdS black shells*)

---

## Executive Summary & Main Results

We give a complete analytical and numerical resolution of the nonradial ($\ell \ge 1$) linear dynamical stability problem for the nonrotating spherical anti-de Sitter (AdS) black shell equilibrium separating an interior $\mathrm{AdS}_4$ region ($f_-(r) = \alpha_0(1 + k^2 r^2)$) from an exterior Schwarzschild spacetime ($f_+(r) = 1 - 2M/r$) at the Buchdahl equilibrium radius $R = \frac{9}{4}M$ (and for general compactness $R > 2M$ and curvature scale $kR > 0$). Matching the perturbed exterior and interior metrics across the displaced shell via the exact gauge-invariant linearized Israel–Darmois junction conditions, including all multi-component shell stresses (tension brane $\rho_\tau$, $2{+}1\mathrm{D}$ radiation gas $\rho_g = 2 p_g$, stiff/open-string matter $\rho_s = p_s$), covariant brane–matter energy-momentum exchange $j^a = -D_b S_{\mathrm{brane}}^{ab}$, finite Unruh-temperature relaxation time $\tau_u$, bulk viscosity $\zeta$, shear viscosity $\eta$, and shear elasticity $\mu$, we answer both parts of **PC-007558** sharply:

1. **Does the equilibrium have growing nonradial modes?**
   **It depends decisively on the shell stress-response sector, the AdS scale $kM$, and the covariant form and relaxation rate of brane–matter energy exchange** — while the **axial (odd-parity, $\ell \ge 2$)** and **dipole ($\ell = 1$)** sectors are **unconditionally stable** for every physically admissible viscoelastic shell ($\eta \ge 0, \mu \ge 0$), the **polar (even-parity, $\ell \ge 2$)** sector admits **five distinct instability mechanisms** and explicit stability windows summarized in Theorems 1–4 below:
   - **Macroscopic AdS black shell ($kM \gg 1$, $R = \frac{9}{4}M$) with frozen brane ($j^a = 0$, radiation gas $c_s^2 = \frac{1}{2}$):** **Linearly stable to ALL nonradial perturbations $\ell \ge 1$** (the exact dynamical counterpart of the nonradial entropy maximum proved in `arXiv:2612.06195` App. D.5), even though the $\ell = 0$ radial mode is unstable.
   - **Macroscopic AdS black shell with barotropic pure-tension response $\delta p = -\delta\sigma$** (used in static Love-number calculations `arXiv:2405.08062`, `arXiv:2606.13014`): **Catastrophically unstable at every $\ell \ge 2$** ($\omega_2 = 0.4263i/M$, $\omega_5 = 0.8562i/M$, $\sigma_\ell \sim \frac{4}{27M}\ell$), despite having positive static electric Love numbers $k_\ell^E > 0$.
   - **Microscopic/small-$kM$ AdS bubbles ($k^2 M^2 < k_{\mathrm{warp}}^2 M^2 = \frac{10\sqrt{97}-22}{729} \approx 0.104923$, where $p_0/\sigma_0 > 0$):** **Unstable to short-wavelength transverse warping** ($\omega_{\mathrm{warp}}^2 \approx -(p_0/\sigma_0)(f_0/R^2)\ell^2 < 0$, reproducing `arXiv:2207.13754`), with each finite-$\ell$ onset threshold $k_{\mathrm{crit}}^2(\ell)$ coinciding exactly with the static Love-number poles of `arXiv:2606.13014`. Moreover, for a frozen radiation shell ($c_s^2 = \frac{1}{2}$), a **new intermediate quadrupole-unstable window** exists for $0.104923 < k^2 M^2 < 0.188562$ where $p_0/\sigma_0 < 0$ yet $\ell = 2$ remains unstable.
   - **Macroscopic AdS black shell ($kM \gg 1$) with radially stabilizing brane–matter energy exchange ($\alpha < \frac{4}{9}$, $6\alpha - \beta > 2$, `arXiv:2109.09814`):**
     - **Simultaneous radial ($\ell=0$) AND nonradial ($\ell \ge 1$) dynamical stability IS achievable** — e.g., for fluid-expansion exchange (`dlp_theta`) with instantaneous response ($\tau_u = 0$), or with finite Unruh relaxation time $\tau_u > 0$ provided the bulk viscosity satisfies the exact analytical threshold $\zeta > \zeta_{\mathrm{crit}}^{\max} = \frac{\alpha(2-3\beta)\tau_u}{4\pi M(4-9\alpha)}$ (satisfied by six orders of magnitude in the fiducial `arXiv:2109.09814` Case B parameters: $\zeta_{\mathrm{crit}}^{\max} = 1.59\times 10^{-7} \ll \zeta = 0.1$).
     - However, **inviscid finite-rate Unruh relaxation ($\tau_u > 0, \alpha > 0, \zeta = 0$)** triggers a **relaxational anti-damping (negative effective bulk viscosity) overstability** across all $\ell \ge 2$ (exciting both fundamental acoustic modes and photon-sphere-trapped overtones) that **shear viscosity $\eta$ alone cannot unconditionally quench**.
     - **Geometric-area exchange (`dlp_area`, without tangential velocity divergence)** exhibits **superluminal radiative overstability** for $\frac{4}{27} < \alpha < \frac{4}{9}, \beta > 0$ (destabilizing `arXiv:2109.09814` Case A even at $\tau_u = 0$: $\omega_2 = (1.1592 + 0.0090i)/M$, $\omega_5 = (2.5199 + 0.0084i)/M$) and low-$\ell$ monotonic instability for large negative $\beta < \beta_{\mathrm{crit}}(\alpha)$, leaving only a tiny subluminal stable triangle $\alpha \in (0.14230, \frac{4}{27})$, $\beta_{\mathrm{crit}}(\alpha) < \beta < 6\alpha - 2$.
     - **3D-Ricci-scalar exchange (`dg_ricci`, `arXiv:2110.10542`)** collapses via the exact $kR \to \infty$ Gauss identity to $c_{\mathrm{eff,Ricci}}^2 \equiv -\frac{5}{2} < 0$ along the **entire** Buchdahl accretion line $\alpha = \beta + \frac{2}{3}$ ($\alpha \neq \frac{4}{15}$), causing catastrophic instability at every $\ell \ge 2$ — except at Danielsson–Giri's exact unique point $(\alpha, \beta) = (\frac{4}{15}, -\frac{2}{5})$, where both coefficients cancel identically ($0/0$ Gauss degeneracy) and subleading $O(1/kR)$ dynamics show zero purely imaginary growing modes.

2. **Which exact features of the shell response determine whether small nonspherical disturbances grow?**
   Precisely **five structural features** of the shell constitutive law and energy-exchange response control nonradial stability:
   1. **Sign of the background pressure-to-density ratio $p_0/\sigma_0$** (controls high-$\ell$ transverse warping; stable iff $p_0/\sigma_0 \le 0$, i.e. $k^2 M^2 \ge \frac{10\sqrt{97}-22}{729}$ at $R = \frac{9}{4}M$).
   2. **Real part of the effective tangential sound speed squared $\operatorname{Re} c_{\mathrm{eff}}^2(\omega)$ relative to the self-gravitational low-$\ell$ Jeans threshold $c_{s,\mathrm{crit}}^2(\ell, R/M)$** (strictly positive inside the photon sphere $2M < R < 3M$, vanishing identically at $R = 3M$, maximal at $\ell = 2$ with $c_{s,\mathrm{crit}}^2(2, \frac{9}{4}M) = 0.2817541892$; unstable if $c_{\mathrm{eff}}^2 < c_{s,\mathrm{crit}}^2(\ell)$).
   3. **Covariant form of the tangential brane–matter momentum transfer $j_A = -D_A \delta\rho_\tau$** (purely temporal $j^a = q u^a$ freezes $\delta\rho_\tau = 0$ for $\ell \ge 1$; coupling to fluid expansion $F = D_a u^a$, geometric area $\gamma_A$, or intrinsic Ricci scalar $R^{(3)}$ produces qualitatively opposite nonradial stability diagrams despite identical $\ell = 0$ radial dynamics!).
   4. **Imaginary part of the effective sound speed / effective bulk viscosity $\zeta_{\mathrm{eff}}(\omega) = \zeta - \zeta_{\mathrm{ex}}(\omega)$** induced by finite Unruh-temperature relaxation $\tau_u > 0$ (overstable whenever $\zeta < \zeta_{\mathrm{crit}}(\omega) = \frac{\alpha(2-3\beta)\tau_u}{4\pi M(4-9\alpha + 4\omega^2\tau_u^2/f_0)}$; unconditionally quenched for all $\ell \ge 2$ iff $\zeta > \zeta_{\mathrm{crit}}^{\max}$).
   5. **Sign of the phase-shifted area coupling $\beta$ in superluminal geometric-area exchange** (radiative overstability iff $c_{\mathrm{eff}}^2 > 1$ and $\beta > 0$). By contrast, **non-negative shear viscosity $\eta \ge 0$ and shear modulus $\mu \ge 0$** never trigger axial instabilities (Theorem 1), cannot destabilize an already-stable frozen shell, and cannot unconditionally quench isotropic compressional anti-damping because large $\eta$ freezes tangential flow ($v_{\mathrm{pol}} \to 0$).

---

## 1. Background Spherical AdS Black Shell Equilibrium

Throughout we use geometric units $G = c = 1$ and time dependence $e^{-i\omega t}$, so **growing modes lie in the open upper half complex frequency plane (UHP) $\operatorname{Im}\omega > 0$**.

### 1.1 Spacetime Geometry and Israel–Darmois Matching

Consider a static spherically symmetric spacetime divided by a thin timelike shell $\Sigma$ at areal radius $r = R > 2M$:
$$
ds_\pm^2 = -f_\pm(r)\,dt^2 + \frac{dr^2}{h_\pm(r)} + r^2\big(d\theta^2 + \sin^2\theta\,d\phi^2\big),
$$
where:
- **Exterior ($r > R$, Schwarzschild vacuum):**
  $$
  f_+(r) = h_+(r) = 1 - \frac{2M}{r}, \qquad f_0 \equiv f_+(R) = 1 - \frac{2M}{R}, \qquad s_+ \equiv \sqrt{h_+(R)} = \sqrt{f_0} \in (0, 1).
  $$
- **Interior ($0 \le r < R$, pure $\mathrm{AdS}_4$ with cosmological constant $\Lambda_- = -3k^2 < 0$):**
  $$
  h_-(r) = 1 + k^2 r^2, \qquad f_-(r) = \alpha_0\,h_-(r), \qquad \alpha_0 \equiv \frac{f_0}{1 + k^2 R^2}, \qquad s_- \equiv \sqrt{h_-(R)} = \sqrt{1 + k^2 R^2} \ge 1.
  $$
Because $\alpha_0$ matches $f_-(R) = f_+(R) = f_0$, a single global Killing time $t$ spans both regions, and the induced background 3-metric on $\Sigma$ is
$$
\gamma_{ab}^{(0)}\,dy^a dy^b = -f_0\,dt^2 + R^2\big(d\theta^2 + \sin^2\theta\,d\phi^2\big), \qquad u_{(0)}^a = \Big(\frac{1}{s_+}, 0, 0\Big).
$$
With outward-pointing unit normal $n_\pm^\mu = (0, \sqrt{h_\pm}, 0, 0)$, the background extrinsic curvature components on each side are
$$
K^t{}_{t,\pm} = \frac{f'_\pm(R)}{2 f_0}\sqrt{h_\pm(R)} = \begin{cases} \dfrac{M}{R^2 s_+}, & (+), \\[6pt] \dfrac{k^2 R}{s_-}, & (-), \end{cases}
\qquad
K^\theta{}_{\theta,\pm} = K^\phi{}_{\phi,\pm} = \frac{s_\pm}{R}.
$$
Let $I^a{}_b \equiv K^a{}_b - \delta^a_b K$ and denote jumps by $[[X]] \equiv X_+ - X_-$ and averages by $\langle X \rangle \equiv \frac{1}{2}(X_+ + X_-)$. The Israel–Darmois junction conditions $[[I^a{}_b]] = -8\pi S^a{}_b$ with $S^a{}_b = \operatorname{diag}(-\sigma_0, p_0, p_0)$ yield:
$$
\sigma_0 = \frac{s_- - s_+}{4\pi R} > 0, \qquad
p_0 = \frac{1}{8\pi R}\!\left(\frac{1 - M/R}{s_+} - \frac{1 + 2k^2 R^2}{s_-}\right),
\tag{1.1}
$$
$$
\sigma_0 + p_0 = \frac{1}{8\pi R}\!\left(\frac{3M/R - 1}{s_+} + \frac{1}{s_-}\right),
\tag{1.2}
$$
which identically satisfy the normal Gauss constraint (verified symbolically in Check 1 of `verify_all.py`):
$$
8\pi \langle K^a{}_b \rangle S^b{}_a + 3k^2 = 0.
\tag{1.3}
$$

### 1.2 Buchdahl Equilibrium ($R = \frac{9}{4}M$) and Three-Component Matter Decomposition

In the AdS black shell model of Danielsson–Dibitetto–Giri (`arXiv:1705.10172`) and Danielsson–Lehner–Pretorius (`arXiv:2109.09814`), the stationary equilibrium sits at the Buchdahl radius
$$
R = \frac{9}{4}M \quad \Longrightarrow \quad f_0 = \frac{1}{9}, \quad s_+ = \frac{1}{3}, \quad \frac{3M}{R} - 1 = \frac{1}{3}, \quad a_{R0} = K^t{}_{t,+} = \frac{M}{R^2 s_+} = \frac{4}{3R} = \frac{16}{27M},
\tag{1.4}
$$
so that $\sigma_0 + p_0 = \frac{1}{8\pi R}(1 + 1/s_-) \to \frac{1}{8\pi R} = \frac{1}{18\pi M}$ as $kR \to \infty$. Following `arXiv:2109.09814` Eqs. (19)–(24), the total shell stress-energy decomposes into three components:
1. A **nucleated tension brane** ($p_\tau = -\rho_\tau$, $S_{\mathrm{brane}}^{ab} = -\rho_\tau \gamma^{ab}$),
2. A **$2{+}1\mathrm{D}$ massless radiation gas** ($p_g = \frac{1}{2}\rho_g$),
3. A **stiff / open-string matter component** ($p_s = \rho_s$, carrying an $O(1/kR)$ subleading fraction).

At equilibrium $R = \frac{9}{4}M$:
$$
\sigma_0 = \rho_{\tau 0} + \rho_{g0} + \rho_{s0}, \qquad p_0 = -\rho_{\tau 0} + \frac{1}{2}\rho_{g0} + \rho_{s0},
$$
with explicit large-$kR$ values $\rho_{g0} = \frac{kR + (kR-1)s_-}{12\pi k R^2 s_-} \to \frac{1}{12\pi R}$, $\rho_{s0} = \frac{1}{16\pi k R^2} = O(1/kR)$, and $\rho_{\tau 0} = \sigma_0 - \rho_{g0} - \rho_{s0} = \frac{k}{4\pi} - \frac{1}{6\pi R} + O(1/kR^2)$.

Evaluating $p_0 = 0$ from Eq. (1.1) at $R = \frac{9}{4}M$ gives $6 s_-^2 - 5 s_- - 3 = 0$, whose unique physical root $s_- = \frac{5 + \sqrt{97}}{12} > 1$ determines the exact sign-change threshold of the equilibrium tangential pressure:
$$
p_0 > 0 \iff k^2 M^2 < k_{\mathrm{warp}}^2 M^2 \equiv \frac{16}{81}\cdot\frac{5\sqrt{97} - 11}{72} = \frac{10\sqrt{97} - 22}{729} \approx 0.1049226036 \quad (k_{\mathrm{warp}} M \approx 0.32391759).
\tag{1.5}
$$
For all macroscopic AdS black shells ($kM \gg 1$), $p_0/\sigma_0 = -1 + \frac{2}{9 kM} + O((kM)^{-2}) < 0$.

---

## 2. Exact Linearized Bulk Perturbations and Perturbed Israel–Darmois Junction Conditions

Decomposing linear metric perturbations into spherical harmonics $Y_{\ell m}(\theta, \phi)$ (setting $m = 0$ by spherical symmetry without loss of generality, with $\lambda_L \equiv \ell(\ell+1)$ and $\lambda_Z \equiv \frac{1}{2}(\ell-1)(\ell+2)$), the axial (odd-parity) and polar (even-parity) sectors decouple completely. We work in Regge–Wheeler gauge (`gr-qc/0502028`, `arXiv:0909.0287`, `arXiv:1912.07616`) on each bulk side separately, while tracking the exact shell embedding $r_\pm(t, \theta) = R + \delta r_\pm(\omega) Y_\ell(\theta) e^{-i\omega t}$.

### 2.1 Bulk Master Equations and Exact Interior $\mathrm{AdS}_4$ Solutions

- **Axial sector ($\ell \ge 2$):** With $h_{t\phi} = h_0(r)(-\sin\theta\,Y'_\ell)e^{-i\omega t}$, $h_{r\phi} = h_1(r)(-\sin\theta\,Y'_\ell)e^{-i\omega t}$, the Regge–Wheeler master function $\Psi_\pm^{\mathrm{ax}}(r) \equiv \frac{\sqrt{f_\pm h_\pm}}{r} h_{1,\pm}(r)$ obeys
  $$
  \frac{d^2\Psi_\pm^{\mathrm{ax}}}{dr_{*,\pm}^2} + \Big(\omega^2 - V_\pm^{\mathrm{RW}}(r)\Big)\Psi_\pm^{\mathrm{ax}} = 0, \qquad \frac{dr}{dr_{*,\pm}} = \sqrt{f_\pm(r) h_\pm(r)},
  \tag{2.1}
  $$
  where $V_+^{\mathrm{RW}}(r) = f_+(r)\!\left(\frac{\lambda_L}{r^2} - \frac{6M}{r^3}\right)$ and $V_-^{\mathrm{RW}}(r) = f_-(r)\frac{\lambda_L}{r^2}$, with $h_{0,\pm} = \frac{i}{\omega}\sqrt{f_\pm h_\pm}\frac{d}{dr}(r\sqrt{h_\pm/f_\pm}\,\Psi_\pm^{\mathrm{ax}}) = \frac{i\sqrt{f_\pm h_\pm}}{\omega}\frac{d}{dr}(r\Psi_\pm^{\mathrm{ax}})$ (since $h_\pm/f_\pm$ is constant on each side).
- **Polar sector ($\ell \ge 2$):** With $h_{\mu\nu} = \operatorname{diag}(f H_0, H_2/h, r^2 K, r^2\sin^2\theta\,K)Y_\ell e^{-i\omega t} + 2 H_1 Y_\ell e^{-i\omega t}\,dt\,dr$, vacuum Einstein equations on both sides force $H_{2,\pm} = H_{0,\pm}$ in the bulk, determine $H_{0,\pm}, K'_\pm, H'_{0,\pm}$ algebraically from $(K_\pm, H_{1,\pm})$, and reduce to the Zerilli equation
  $$
  \frac{d^2\Psi_\pm^{\mathrm{Z}}}{dr_{*,\pm}^2} + \Big(\omega^2 - V_\pm^{\mathrm{Z}}(r)\Big)\Psi_\pm^{\mathrm{Z}} = 0,
  \tag{2.2}
  $$
  where $V_+^{\mathrm{Z}}(r) = \frac{2 f_+(r)}{r^3(\lambda_Z r + 3M)^2}\big[\lambda_Z^2(\lambda_Z+1)r^3 + 3\lambda_Z^2 M r^2 + 9\lambda_Z M^2 r + 9M^3\big]$ on the exterior Schwarzschild side, and $V_-^{\mathrm{Z}}(r) = V_-^{\mathrm{RW}}(r) = \alpha_0(1+k^2 r^2)\frac{\lambda_L}{r^2}$ on the interior $\mathrm{AdS}_4$ side (where Schwarzschild mass $M_- = 0$).
- **Exact closed-form regular interior $\mathrm{AdS}_4$ solution:** Introducing the tortoise coordinate $x \equiv \arctan(kr) \in (0, x_R]$ ($x_R \equiv \arctan(kR)$) and rescaled frequency $\hat\omega \equiv \frac{\omega}{k\sqrt{\alpha_0}}$, both axial and polar interior equations take the exact Pöschl–Teller form
  $$
  \frac{d^2\Psi_-}{dx^2} + \left(\hat\omega^2 - \frac{\ell(\ell+1)}{\sin^2 x}\right)\Psi_- = 0.
  \tag{2.3}
  $$
  The unique solution regular at the origin $x = 0$ ($\Psi_- \sim x^{\ell+1}$) has logarithmic derivative $u_\ell(x_R) \equiv \Psi'_-(x_R)/\Psi_-(x_R)$ (with $L_- \equiv h_-(R)\Psi'_-(R)/\Psi_-(R) = k\,u_\ell(x_R)$) generated by the exact Riccati ladder
  $$
  u_0(x_R) = \hat\omega\cot(\hat\omega x_R), \qquad u_n(x_R) = -n\cot x_R - \frac{\hat\omega^2 - n^2}{u_{n-1}(x_R) - n\cot x_R} \quad (n = 1, \dots, \ell),
  \tag{2.4}
  $$
  which is evaluated directly forward for $kR \ge 2$ and via the exact inverted Miller backward continued-fraction recursion $u_{n-1}(x_R) = n\cot x_R - \frac{\hat\omega^2 - n^2}{u_n(x_R) + n\cot x_R}$ for $kR < 2$. For $\operatorname{Im}\omega > 0$, $u_\ell(x_R)$ is strictly **holomorphic** (all interior $\mathrm{AdS}_4$ normal modes lie strictly on the real $\omega$-axis).
- **Exterior outgoing/decaying boundary condition:** For $\operatorname{Im}\omega > 0$, the unique outgoing exterior solution decays exponentially as $\Psi_+ \sim e^{i\omega r_*} \to 0$ as $r_* \to +\infty$, and its logarithmic derivative $L_+(\omega) \equiv f_+(R)\Psi'_+(R)/\Psi_+(R)$ is **holomorphic throughout the open UHP $\operatorname{Im}\omega > 0$** (verified via both factored implicit-midpoint + Richardson integration and independent `DOP853` with relative error $< 10^{-7}$ in Check 4).

### 2.2 Perturbed First and Second Fundamental Forms, Conservation Laws, and Covariant Shear

In the **polar sector**, perturbing the induced metric $\gamma_{ab}$ and Israel tensor $I^a{}_b$ on each side $\pm$ with displacement $\delta r_\pm$ yields (verified symbolically to exact zero residual in Check 1 of `verify_all.py`):
- **First junction condition ($[[\delta\gamma_{ab}]] = 0$):**
  $$
  \left[\left[K + \frac{2}{R}\delta r\right]\right] = 0, \qquad \left[\left[H_0 - \frac{f'}{f_0}\delta r\right]\right] = 0,
  \tag{2.5}
  $$
  giving common shell metric perturbations $\gamma_A \equiv K_\pm + \frac{2}{R}\delta r_\pm$ and $\gamma_{TT} \equiv H_{0,\pm} - \frac{f'_\pm}{f_0}\delta r_\pm$.
- **Second junction condition ($[[\delta I^a{}_b]] = -8\pi\,\delta S^a{}_b$):** Decomposing the shell stress-energy perturbation into energy density $\delta\sigma$, isotropic pressure $\delta p$, momentum flux $J_{\mathrm{pol}} = (\sigma_0+p_0) v_{\mathrm{pol}}$, and traceless angular shear stress $\Pi_{\mathrm{pol}}$ (defined by $\delta S^\theta{}_\theta - \delta S^\phi{}_\phi = 2\Pi_{\mathrm{pol}}(Y''_\ell - \cot\theta\,Y'_\ell)$):
  $$
  \begin{aligned}
  8\pi\,\delta\sigma &= \left[\left[\frac{H_0\sqrt{h}}{R} - K'\sqrt{h} + \delta r\left(-\frac{h'}{R\sqrt{h}} + \frac{2\sqrt{h}}{R^2} - \frac{\lambda_L}{R^2\sqrt{h}}\right)\right]\right], \\
  8\pi\,\delta p &= -\left[\left[\frac{H'_0\sqrt{h}}{2} + \frac{i\omega H_1\sqrt{h}}{f_0} + H_0\!\left(\frac{f'\sqrt{h}}{4f_0} + \frac{\sqrt{h}}{2R}\right) - \frac{K'\sqrt{h}}{2} \right.\right. \\
  &\qquad\quad \left.\left. + \delta r\!\left(-\frac{f'h'}{4f_0\sqrt{h}} - \frac{f''\sqrt{h}}{2f_0} + \frac{\omega^2}{f_0\sqrt{h}} + \frac{(f')^2\sqrt{h}}{2f_0^2} - \frac{h'}{2R\sqrt{h}} + \frac{\sqrt{h}}{R^2} - \frac{\lambda_L}{2R^2\sqrt{h}}\right)\right]\right], \\
  8\pi\,J_{\mathrm{pol}} &= -s_+\left[\left[\frac{H_1\sqrt{h}}{2f_0} - \frac{i\omega\,\delta r}{f_0\sqrt{h}}\right]\right], \qquad
  8\pi\,\Pi_{\mathrm{pol}} = \left[\left[\frac{\delta r}{R^2\sqrt{h}}\right]\right].
  \end{aligned}
  \tag{2.6}
  $$
  Notice that for **isotropic shells** ($\Pi_{\mathrm{pol}} = 0$), Eq. (2.6) forces $\delta r_+ / s_+ = \delta r_- / s_- \equiv \xi$ (a single proper normal displacement); for **viscous/elastic shells** ($\Pi_{\mathrm{pol}} \neq 0$), $\delta r_+ / s_+ - \delta r_- / s_- = 8\pi R^2 \Pi_{\mathrm{pol}} \neq 0$, which stays $O(1)$ even as $kR \to \infty$!
- **Exact linearized shell conservation laws:** Eliminating $(K_+, H_{1,+})$ via Eq. (2.5) and keeping $(K_-, H_{1,-}, \delta r_+, \delta r_-)$ completely arbitrary, Check 1 of `verify_all.py` proves identically to exact zero:
  $$
  \begin{aligned}
  -\frac{i\omega}{s_+}\delta\sigma + (\sigma_0+p_0)\!\left(-\frac{i\omega}{s_+}\gamma_A\right) - \frac{\lambda_L}{R^2} J_{\mathrm{pol}} &= 0 \quad (\text{Codazzi Energy}), \\
  -\frac{i\omega}{s_+} J_{\mathrm{pol}} + \delta p - \frac{1}{2}(\sigma_0+p_0)\gamma_{TT} - \frac{\lambda_L - 2}{2}\Pi_{\mathrm{pol}} &= 0 \quad (\text{Codazzi Momentum}), \\
  \langle\delta K^a{}_b\rangle S^b{}_a + \langle K^a{}_b\rangle \delta S^b{}_a &= 0 \quad (\text{Linearized Normal Gauss}).
  \end{aligned}
  \tag{2.7}
  $$
  A direct algebraic corollary of Codazzi Energy is the exact identity for the 3-fluid expansion scalar $\theta_{\mathrm{exp}} \equiv D_a u^a$:
  $$
  \theta_{\mathrm{exp}} = -\frac{i\omega}{s_+}\gamma_A - \frac{\lambda_L}{R^2} v_{\mathrm{pol}} = +\frac{i\omega}{s_+(\sigma_0 + p_0)}\,\delta\sigma,
  \tag{2.8}
  $$
  which holds identically for all $(R, M, k, \omega, \ell)$ and arbitrary $\Pi_{\mathrm{pol}}$!
- **Exact 3D covariant viscoelastic shear tensor:** Computing $\sigma_{ab} \equiv \frac{1}{2}(D_a u_b + D_b u_a + u_a a_b + u_b a_a) - \frac{1}{2}\theta_{\mathrm{exp}}(\gamma_{ab} + u_a u_b)$ on the perturbed 3-metric $\gamma_{ab}$ symbolically in Check 1 gives:
  $$
  \sigma_{\theta\phi}^{\mathrm{ax}} = -\frac{1}{2} v_{\mathrm{ax}}\sin\theta\,(Y''_\ell - \cot\theta\,Y'_\ell) \quad (\text{$h_0$ cancels identically!}),
  \qquad
  \sigma_{\theta\theta}^{\mathrm{pol}} - \frac{\sigma_{\phi\phi}^{\mathrm{pol}}}{\sin^2\theta} = v_{\mathrm{pol}}\,(Y''_\ell - \cot\theta\,Y'_\ell).
  \tag{2.9}
  $$
  Thus a standard covariant Kelvin–Voigt viscoelastic shear stress $\delta S_{ab}^{\mathrm{visco}} = -2\!\left(\eta + \frac{i s_+\mu}{\omega}\right)\sigma_{ab}$ (with shear viscosity $\eta \ge 0$ and shear modulus $\mu \ge 0$) yields identically $\Pi_{\mathrm{pol}} = -\frac{1}{R^2}\!\left(\eta + \frac{i s_+\mu}{\omega}\right) v_{\mathrm{pol}}$ in the polar sector and $\Pi_{\mathrm{ax}} = -\frac{1}{R^2}\!\left(\eta + \frac{i s_+\mu}{\omega}\right) v_{\mathrm{ax}}$ in the axial sector.

### 2.3 Covariant Brane–Matter Energy Exchange and Constitutive Closure

Since the brane stress tensor is $S_{\mathrm{brane}}^{ab} = -\rho_\tau \gamma^{ab}$, its covariant divergence is identically
$$
D_b S_{\mathrm{brane}}^{ab} = -D^a \rho_\tau = j^a, \qquad D_b S_{\mathrm{matter}}^{ab} = -j^a, \qquad D_b(S_{\mathrm{brane}}^{ab} + S_{\mathrm{matter}}^{ab}) = 0.
\tag{2.10}
$$
**Crucial nonradial integrability constraint:** Because $j_a = -D_a\rho_\tau$ must be an exact gradient on the 3D worldvolume $\Sigma$:
- If energy exchange were purely temporal ($j^a = q u^a$ with $j_A = 0$), then $D_A\delta\rho_\tau = 0 \implies \delta\rho_\tau \equiv 0$ identically for ALL nonradial harmonics $\ell \ge 1$! Thus a purely temporal exchange vector decouples completely from nonradial modes, collapsing them to the frozen-brane ($c_s^2 = \frac{1}{2}$) sector.
- Any nonradial brane tension perturbation $\delta\rho_\tau \neq 0$ MUST be accompanied by a tangential force transfer $j_A = -D_A \delta\rho_\tau$, corresponding to an integrable scalar constitutive law of the form introduced in `arXiv:2109.09814` Eqs. (84)–(88) and `arXiv:2110.10542` Eq. (3.4):
  $$
  \left(1 - \frac{i\omega\tau_u}{s_+}\right)\delta\rho_\tau = -3\rho_{g0}\!\left[\alpha\,\frac{\delta a_R}{a_{R0}} + \left(1 - \frac{i\omega\tau_u}{s_+}\right)\frac{\beta}{2}\,F_{\mathrm{pert}}\right],
  \tag{2.11}
  $$
  where $\delta a_R = \delta K^t{}_{t,+}$ is the proper exterior Unruh acceleration perturbation, $\tau_u \ge 0$ is the finite relaxation timescale to local Unruh temperature equilibrium (`arXiv:2109.09814` Eq. (86)), and $F_{\mathrm{pert}}$ is the covariant nonradial generalization of the radial area-strain $\frac{2\delta R}{R}$:
  1. **Fluid-expansion exchange (`dlp_theta`):** $F_{\mathrm{pert}} = \int \theta_{\mathrm{exp}}\,d\tau = \frac{i s_+}{\omega}\theta_{\mathrm{exp}} = -\frac{\delta\sigma}{\sigma_0 + p_0}$ (by Eq. (2.8)).
  2. **Geometric-area exchange (`dlp_area`):** $F_{\mathrm{pert}} = \gamma_A = K_+ + \frac{2}{R}\delta r_+$ (local area perturbation without tangential velocity divergence).
  3. **3D-Ricci-scalar exchange (`dg_ricci`, `arXiv:2110.10542` Eq. (3.4)):** $F_{\mathrm{pert}} = -\frac{\delta R^{(3)}}{R^{(3)}_0}$, where $R^{(3)}_0 = \frac{2}{R^2}$ and $\delta R^{(3)} = \!\left(\frac{\lambda_L - 2}{R^2} - \frac{2\omega^2}{f_0}\right)\gamma_A - \frac{\lambda_L}{R^2}\gamma_{TT}$.

Including bulk viscosity $\zeta \ge 0$ and the radiation + stiff-matter equations of state ($\delta p_g = \frac{1}{2}\delta\rho_g$, $\delta p_s = \delta\rho_s$, $\delta p_\tau = -\delta\rho_\tau$) yields the exact constitutive closure
$$
\delta p = \frac{1}{2}\delta\sigma - \frac{3}{2}\delta\rho_\tau + \frac{1}{2}\delta\rho_s - \zeta\,\theta_{\mathrm{exp}},
\tag{2.12}
$$
with $\delta\rho_s = -2\rho_{s0}\int\theta_{\mathrm{exp}}\,d\tau = O(1/kR) \to 0$ as $kR \to \infty$.

### 2.4 Radial ($\ell = 0$) Cross-Check and Dipole ($\ell = 1$) Stability

- **Exact $\ell = 0$ limit (Check 4 of `verify_all.py`):** Setting $\ell = 0$ at $R = \frac{9}{4}M$, $kR \to \infty$ with $s \equiv -i\omega/s_+$ reproduces the exact inviscid radial dispersion relation
  $$
  (4 - 9\alpha)\,s^2 = \frac{64}{81}(2 - 6\alpha + \beta) \quad \Longleftrightarrow \quad \text{radially stable iff } \alpha < \frac{4}{9} \text{ and } 6\alpha - \beta > 2,
  \tag{2.13}
  $$
  matching `arXiv:2109.09814` verbatim. Furthermore, for finite relaxation time $\tau_u > 0$ and $\zeta = 0$, the exact radial cubic is $4\tau_u s^3 + (4-9\alpha)s^2 - \frac{64}{81}(2+\beta)\tau_u s + \frac{64}{81}(6\alpha-\beta-2) = 0$, whose Routh–Hurwitz determinant is
  $$
  a_2 a_1 - a_3 a_0 = -\frac{64}{27}\,\alpha(2 - 3\beta)\,\tau_u < 0 \qquad (\forall\,\alpha > 0,\; 2 - 3\beta > 0,\; \tau_u > 0),
  \tag{2.14}
  $$
  revealing the **exact same relaxational anti-damping mechanism** at $\ell = 0$ that we uncover at all $\ell \ge 2$ in Theorem 4 (explaining why `arXiv:2109.09814` required nonzero bulk viscosity $\zeta$ to stabilize finite-$\tau_u$ simulations!).
- **Dipole ($\ell = 1$, $\lambda_L = 2$) sector:** Both $Y''_1 - \cot\theta\,Y'_1 \equiv 0$ and the bulk Weyl tensor vanish identically for $\ell = 1$ in vacuum Schwarzschild and pure $\mathrm{AdS}_4$ — there are no propagating $\ell = 1$ gravitational degrees of freedom. In the axial sector, the unique asymptotically flat, regular solution is a stationary frame-dragging spin shift $h_{0,+} = -2\delta J/r$, $h_{0,-} = -(2\delta J/R^3)r^2$ ($\omega = 0$); in the polar sector, the unique solution is a center-of-mass translation ($\omega = 0$). **Zero $\ell = 1$ growing modes exist.**

---

## 3. Theorem 1: Unconditional Axial ($\ell \ge 2$) Viscoelastic Stability

**Theorem 1 (Unconditional Axial Stability — Finite $kR$ and $kR \to \infty$).** *Consider any spherical AdS black shell ($R > 2M$, $k \ge 0$, $\sigma_0 > 0$) satisfying the Null Energy Condition $\sigma_0 + p_0 > 0$ (which holds automatically for all $2M < R \le 3M$ and all $k \ge 0$, including $R = \frac{9}{4}M$), endowed with arbitrary non-negative shear viscosity $\eta \ge 0$ and shear modulus $\mu \ge 0$. Then for every multipole $\ell \ge 2$, there exist **no axial growing modes** in the open upper half-plane $\operatorname{Im}\omega > 0$.*

### Proof

In the axial sector, the linearized first and second Israel–Darmois junction conditions read
$$
[[h_0]] = 0 \;\Longleftrightarrow\; \left[\left[\frac{d}{dr}(r\Psi^{\mathrm{ax}})\right]\right] = 0,
\qquad
\left[\left[\frac{\Psi^{\mathrm{ax}}}{\sqrt{h}}\right]\right] = 16\pi R\,\Pi_{\mathrm{ax}} = -\frac{16\pi}{R}\!\left(\eta + \frac{i s_+\mu}{\omega}\right) v_{\mathrm{ax}},
\tag{3.1}
$$
together with the axial Codazzi momentum conservation equation (from $\delta I^t{}_\phi = -8\pi\delta S^t{}_\phi$):
$$
8\pi(\sigma_0 + p_0)\!\left(v_{\mathrm{ax}} + \frac{h_0}{s_+}\right) = \frac{i s_+(\lambda_L - 2)}{2\omega R}\left[\left[\frac{\Psi^{\mathrm{ax}}}{\sqrt{h}}\right]\right].
\tag{3.2}
$$
Define the boundary variables $\chi_\pm \equiv \Psi_\pm^{\mathrm{ax}}(R)/\sqrt{h_\pm(R)}$, $\Delta\chi \equiv \chi_+ - \chi_-$, and $\eta_0 \equiv \frac{i\omega}{s_+} h_0(R)/(-f_0)$ so that $\left.\frac{d\Psi_\pm^{\mathrm{ax}}}{dr_{*,\pm}}\right|_R = \frac{s_+ h_\pm(R)}{R}\big(\eta_0 - \sqrt{h_\pm(R)}\,\chi_\pm\big)$? Let us write it explicitly using $h_0 = \frac{i f_0}{\omega}\frac{d}{dr}(r\Psi_+^{\mathrm{ax}}) = \frac{i f_0}{\omega}\frac{d}{dr}(r\Psi_-^{\mathrm{ax}})$:
$$
\left.\frac{d\Psi_\pm^{\mathrm{ax}}}{dr_{*,\pm}}\right|_{r=R} = \sqrt{f_0 h_\pm}\left(\frac{1}{R}\frac{d}{dr}(r\Psi_\pm^{\mathrm{ax}}) - \frac{\Psi_\pm^{\mathrm{ax}}}{R}\right) = \frac{s_+ h_\pm}{R}\!\left(\eta_0 - s_\pm\chi_\pm\right), \qquad \eta_0 \equiv -\frac{i\omega}{f_0}\,h_0(R).
\tag{3.3}
$$
Suppose for contradiction that a growing axial mode exists with $\omega = \omega_R + i\omega_I$, $\omega_I > 0$. Since $\Psi_+^{\mathrm{ax}}$ decays exponentially as $r_* \to +\infty$ and $\Psi_-^{\mathrm{ax}}(0) = 0$, multiplying Eq. (2.1) by $(\Psi_\pm^{\mathrm{ax}})^*$, integrating over $(-\infty, R^-)$ with weight $1/h_-(R)$ and over $(R^+, +\infty)$ with weight $1/h_+(R)$, integrating by parts, and adding yields the exact weighted energy identity
$$
\omega^2 \mathcal{N} - \mathcal{E}_{\mathrm{bulk}} = \mathcal{B}_{\mathrm{fin}},
\tag{3.4}
$$
where both bulk integrals are strictly positive:
$$
\mathcal{N} \equiv \frac{1}{h_-}\int_0^{R^-} |\Psi_-^{\mathrm{ax}}|^2\,dr_{*,-} + \frac{1}{h_+}\int_{R^+}^{\infty} |\Psi_+^{\mathrm{ax}}|^2\,dr_{*,+} > 0,
$$
$$
\mathcal{E}_{\mathrm{bulk}} \equiv \frac{1}{h_-}\int_0^{R^-}\!\!\big(|\partial_{r_*}\Psi_-^{\mathrm{ax}}|^2 + V_-^{\mathrm{RW}}|\Psi_-^{\mathrm{ax}}|^2\big)dr_{*,-} + \frac{1}{h_+}\int_{R^+}^{\infty}\!\!\big(|\partial_{r_*}\Psi_+^{\mathrm{ax}}|^2 + V_+^{\mathrm{RW}}|\Psi_+^{\mathrm{ax}}|^2\big)dr_{*,+} > 0
$$
(noting $V_+^{\mathrm{RW}} = f_+(\lambda_L/r^2 - 6M/r^3) > f_+(6 - 3)/r^2 > 0$ for all $\ell \ge 2$ and $r > 2M$, and $V_-^{\mathrm{RW}} > 0$), while the boundary functional is
$$
\mathcal{B}_{\mathrm{fin}} = \frac{s_+}{R}\!\left[\Delta\chi^*\,\eta_0 - s_+|\chi_+|^2 + s_-|\chi_-|^2\right].
\tag{3.5}
$$
**Inviscid case ($\eta = \mu = 0$):** Here $\Delta\chi = 0$ ($\chi_+ = \chi_- = \chi$), so $\mathcal{B}_{\mathrm{fin}} = \frac{s_+}{R}(s_- - s_+)|\chi|^2 = 4\pi s_+\sigma_0|\chi|^2 \ge 0$, whence $\omega^2 = (\mathcal{E}_{\mathrm{bulk}} + 4\pi s_+\sigma_0|\chi|^2)/\mathcal{N} > 0$ is strictly real positive — immediate contradiction with $\omega_I > 0$.

**General viscoelastic case ($\eta \ge 0, \mu \ge 0$):** Completing the square in $\chi_-$ using $s_- > s_+$ ($\sigma_0 > 0$) decomposes $\mathcal{B}_{\mathrm{fin}}$ identically (verified symbolically in Check 2 of `verify_all.py`) into
$$
\mathcal{B}_{\mathrm{fin}} = \underbrace{\frac{s_+}{R}(s_- - s_+)\left|\chi_- - \frac{s_+}{s_- - s_+}\Delta\chi\right|^2}_{\ge\, 0\;\text{(purely real)}} \;+\; \underbrace{\frac{s_+}{R}\!\left(\Delta\chi^*\,\eta_0 - \frac{s_+ s_-}{s_- - s_+}|\Delta\chi|^2\right)}_{\equiv\,\mathcal{B}_{\mathrm{rem}}}.
\tag{3.6}
$$
Multiply Eq. (3.4) by $\omega^* = \omega_R - i\omega_I$ and take the **imaginary part**:
$$
\operatorname{Im}\!\big(\omega^*(\omega^2\mathcal{N} - \mathcal{E}_{\mathrm{bulk}})\big) = \omega_I\big(|\omega|^2\mathcal{N} + \mathcal{E}_{\mathrm{bulk}}\big) > 0,
\tag{3.7}
$$
while the first (real positive) term in Eq. (3.6) contributes $-\omega_I \frac{s_+}{R}(s_- - s_+)|\cdots|^2 \le 0$ to $\operatorname{Im}(\omega^*\mathcal{B}_{\mathrm{fin}})$. Substituting $\Delta\chi = -\frac{16\pi}{R}(\eta + i s_+\mu/\omega)v_{\mathrm{ax}}$ and $\eta_0 = \big(\frac{i\omega}{s_+} - \frac{\lambda_L - 2}{R^2(\sigma_0+p_0)}(\eta + i s_+\mu/\omega)\big)v_{\mathrm{ax}}$ from Eqs. (3.1)–(3.2) into $\mathcal{B}_{\mathrm{rem}}$, Check 2 of `verify_all.py` proves the exact positive-definite factorization:
$$
\operatorname{Im}(\omega^*\mathcal{B}_{\mathrm{rem}}) = -\frac{16\pi\,|v_{\mathrm{ax}}|^2}{R^4(\sigma_0+p_0)|\omega|^2}\Bigg[
  R^2(\sigma_0+p_0)|\omega|^2\big(\eta|\omega|^2 + \mu s_+\omega_I\big)
  + C_{\mathrm{eff}}\,s_+\omega_I\Big((\eta\omega_I + \mu s_+)^2 + \eta^2\omega_R^2\Big)
\Bigg],
\tag{3.8}
$$
where the dimensionless coefficient $C_{\mathrm{eff}}$ satisfies, for ALL $\ell \ge 2$ ($\lambda_L - 2 \ge 4$), ALL $R > 2M$ ($0 < s_+ < 1$), and ALL $k \ge 0$ ($s_- \ge 1$):
$$
C_{\mathrm{eff}} \equiv (\lambda_L - 2) - 16\pi R(\sigma_0+p_0)\frac{s_+ s_-}{s_- - s_+}
\ge 4 - \frac{(1 - 3s_+^2)s_- + 2s_+}{s_- - s_+}
= \frac{3\big[(s_- - 1)(1 + s_+^2) + (1 - s_+)^2\big]}{s_- - s_+} > 0!
\tag{3.9}
$$
Hence $\operatorname{Im}(\omega^*\mathcal{B}_{\mathrm{fin}}) \le 0$ identically, contradicting Eq. (3.7) ($> 0 = \le 0$). Therefore **no axial growing mode exists** in $\operatorname{Im}\omega > 0$. $\square$

Check 9 of `verify_all.py` independently confirms zero UHP winding ($N_{\mathrm{UHP}} = 0$) for the holomorphic axial dispersion determinant across inviscid, shear-viscous ($\eta = 0.5, 5.0$), shear-elastic ($\mu = 0.5$), and viscoelastic ($\eta = 0.5, \mu = 0.5$) shells for $\ell = 2, 3, 5$.

### Resolution of the Negative Odd-Parity Love Number Puzzle (`arXiv:2612.06195`, `arXiv:2606.13014`)

In the Discussion of `arXiv:2612.06195`, Danielsson & Giri noted that the physical meaning of the negative magnetic (odd-parity) tidal Love numbers $k_\ell^B < 0$ computed in `arXiv:2606.13014` ($k_2^B = -0.00306225$, reproduced to 8 digits in Check 4 of `verify_all.py`) was unclear, raising the concern of a possible odd-parity instability. Theorem 1 completely resolves this puzzle:
- Taking $\omega \to 0$ in Eqs. (3.1)–(3.2) with any nonzero shear viscosity $\eta > 0$ drives $v_{\mathrm{ax}} \to 0$ (the **static/hydrostatic fluid limit** $h'_{0,+}(R) - (f'_+/f_0)h_{0,+}(R) = 0$ as $kR \to \infty$), producing the diamagnetic response $k_\ell^B < 0$ of `arXiv:2606.13014`.
- Taking $\omega \to 0$ at $\eta = \mu = 0$ instead yields the **irrotational fluid limit** ($\delta u_\phi = 0$, $[[\Psi^{\mathrm{ax}}/\sqrt{h}]] = 0$, $\Psi_+^{\mathrm{ax}}(R) = 0$ as $kR \to \infty$), which has a distinct negative gravitomagnetic susceptibility.
- In **both** limits, $k_\ell^B < 0$ simply reflects gravitomagnetic diamagnetism (like a conducting/rigid shell expelling external frame-dragging fields), and by Theorem 1 **never** signals an axial dynamical instability.

---

## 4. Theorem 2: Finite-$kR$ Eikonal Factorization and Transverse Warping Instability

**Theorem 2 (Finite-$kR$ Eikonal Factorization & Warping Criterion).** *For an isotropic barotropic shell ($\delta p = c_s^2\delta\sigma$, $\Pi_{\mathrm{pol}} = 0$) at arbitrary finite $kR > 0$ and $R > 2M$, in the short-wavelength eikonal limit $\ell \to \infty$ with rescaled frequency $\Omega \equiv \omega R / \ell$ held fixed, the exact $3\times 3$ polar dispersion determinant $\mathcal{D}_{\mathrm{pol}}(\omega; \ell, R/M, kR)$ factors identically as*
$$
\mathcal{D}_{\mathrm{eik}}(\Omega^2) \propto \sqrt{f_0 - \Omega^2}\,\big(\Omega^2 - c_s^2 f_0\big)\!\left(\Omega^2 + \frac{p_0}{\sigma_0}\,f_0\right) = 0.
\tag{4.1}
$$
*Consequently:*
1. *A **short-wavelength transverse warping instability** ($\omega_{\mathrm{warp}} = +i\sqrt{\frac{p_0}{\sigma_0}}\frac{s_+}{R}\ell$, reproducing `arXiv:2207.13754` PRL 130, 011402) operates if and only if $p_0/\sigma_0 > 0$. At Buchdahl equilibrium $R = \frac{9}{4}M$, this occurs iff $k^2 M^2 < k_{\mathrm{warp}}^2 M^2 = \frac{10\sqrt{97}-22}{729} \approx 0.10492260$.*
2. *Every static electric Love-number pole in `arXiv:2606.13014` is the exact $\omega = 0$ marginal-stability threshold $k_{\mathrm{crit}}^2(\ell)$ where a purely imaginary growing mode $\omega = i\sigma_\ell(k)$ enters the UHP as $k^2$ drops below $k_{\mathrm{crit}}^2(\ell)$.*
3. *For a frozen radiation shell ($c_s^2 = \frac{1}{2}$), a **new intermediate quadrupole-unstable regime** exists for $0.104923 < k^2 M^2 < 0.188562$ ($0.32392 < kM < 0.43424$), where $p_0/\sigma_0 < 0$ (all high-$\ell$ warping modes are stable) yet the $\ell = 2$ mode remains dynamically unstable.*

### Proof & Verification

Substituting $\lambda_L = \ell^2$, $\omega = \Omega\ell/R$, $L_+ = -\frac{Q}{R}\ell$ ($Q \equiv \sqrt{f_0 - \Omega^2}$), and $L_- = +\frac{s_-}{s_+}\frac{Q}{R}\ell$ into the exact $3\times 3$ finite-$kR$ polar determinant on $[Z_+, Z_-, \xi]$ (Eqs. (2.5)–(2.6)) and expanding to leading nonvanishing order in SymPy (Check 3c of `verify_all.py`) yields Eq. (4.1) identically with prefactor strictly independent of $(\Omega, Q, c_s^2)$.

The three physical factors correspond to:
- **Exterior light-cone branch** $\Omega^2 = f_0$ (no UHP root);
- **Tangential acoustic (compressional) branch** $\Omega^2 = c_s^2 f_0$ (stable iff $c_s^2 > 0$, tachyonic iff $c_s^2 < 0$);
- **Transverse membrane-warping branch** $\Omega^2 = -(p_0/\sigma_0)f_0$ (unstable iff $p_0/\sigma_0 > 0$, stable tension ripples iff $p_0/\sigma_0 < 0$).

Check 5 of `verify_all.py` computes the exact finite-$\ell$ marginal thresholds $k_{\mathrm{crit}}^2(\ell)$ and growth rates $\sigma_\ell$ (at $k^2 M^2 = 0.01$, $M=1$) using the exact Miller backward-recurrence interior $\mathrm{AdS}_4$ solution:

| Multipole $\ell$ | $k_{\mathrm{crit}}^2 M^2$ (eq.-seq. `2606.13014`) | $k_{\mathrm{crit}}^2 M^2$ (frozen $c_s^2 = \frac{1}{2}$) | $\sigma_\ell M$ at $k^2M^2 = 0.01$ | Eikonal $\sigma_\ell^{\mathrm{eik}} M$ |
|---:|---:|---:|---:|---:|
| 2 | `0.043014` | `0.188562` | `0.14649` | `0.23745` |
| 3 | `0.061500` | `0.101801` | `0.26094` | `0.33580` |
| 4 | `0.071304` | `0.092224` | `0.36583` | `0.43352` |
| 6 | `0.081703` | `0.090869` | `0.56747` | `0.62823` |
| 10 | `0.090561` | `0.093949` | `0.96144` | `1.01670` |
| 20 | `0.097570` | `0.098451` | `1.93557` | `1.98664` |
| 41 | `0.101291` | `0.101506` | `3.97374` | `4.02264` |
| $\infty$ | `0.104923` | `0.104923` | $\sim 0.0969\,\ell$ | $\sim 0.0969\,\ell$ |

Remarkably, at $\ell = 41$, $k_{\mathrm{crit}}^2 M^2 = 0.101291$ falls precisely between `0.101` and `0.102`, explaining why `arXiv:2606.13014` Fig. 5 observed positive $\ell = 41$ static Love numbers for $k^2 M^2 \in \{0.102, 0.103, 0.104\}$ (above the $\ell = 41$ pole) while poles persist for still higher $\ell$ all the way up to $k_{\mathrm{warp}}^2 M^2 = 0.104923$. For macroscopic AdS black shells ($kM \gg 1$), $p_0/\sigma_0 < 0$ holds with huge margin, so **transverse warping is completely absent**.

---

## 5. Theorem 3: Holographic $kR \to \infty$ Decoupling, Self-Gravitational Low-$\ell$ Jeans Instability, and Photon-Sphere Sign Flip

### 5.1 Exact Holographic Decoupling of the $\mathrm{AdS}_4$ Interior

In the macroscopic black-shell limit $kR \to \infty$ ($s_- = \sqrt{1+k^2 R^2} \to \infty$), rescaling $\hat Z_- \equiv s_- Z_-$ so that $K_- = O(1)$ and enforcing Eq. (2.5) forces $\delta r_- = O(1)$, $\xi = \delta r_-/s_- = O(1/kR) \to 0$, and therefore **every component of the interior $\mathrm{AdS}_4$ Israel tensor vanishes identically at $O(1)$**:
$$
\delta I^a{}_{b,-} = O\!\left(\frac{1}{kR}\right) \longrightarrow 0 \qquad (\text{away from real-axis }\mathrm{AdS}_4\text{ resonances}).
\tag{5.1}
$$
Equivalently, the rigid $\mathrm{AdS}_4$ interior completely decouples from $O(1)$ shell stress perturbations (a holographic Brown–York cancellation), leaving $\delta\sigma, \delta p, J_{\mathrm{pol}}$ determined purely by the exterior Schwarzschild perturbation $(Z_+, \delta r_+)$ (with $\delta r_+ = 0$ for isotropic shells, and $\delta r_+ = 8\pi R^2 s_+ \Pi_{\mathrm{pol}} = O(1)$ for shear-viscous/elastic shells!). Check 3a–b of `verify_all.py` proves two **exact identities** valid for all $(\ell, \omega)$ at $kR \to \infty$:
$$
\delta a_R = 4\pi(\delta\sigma + 2\delta p) \quad (\forall\,R > 2M),
\qquad
\frac{\delta R^{(3)}}{R^{(3)}_0} = \frac{16\pi R}{3}(\delta p - 2\delta\sigma) \quad \Big(\text{at }R = \frac{9}{4}M\Big).
\tag{5.2}
$$

### 5.2 Theorem 3 (Self-Gravitational Low-$\ell$ Jeans Threshold & $R = 3M$ Photon-Sphere Sign Flip)

**Theorem 3 (Self-Gravitational Stability Threshold & Photon-Sphere Sign Flip).** *In the macroscopic black-shell limit $kR \to \infty$, an isotropic barotropic shell ($\delta p = c_s^2\delta\sigma$) at radius $R > 2M$ admits a purely imaginary polar growing mode $\omega = i\sigma_\ell$ ($\sigma_\ell > 0$) if and only if*
$$
c_s^2 < c_{s,\mathrm{crit}}^2(\ell, R/M) \equiv \left.\frac{\delta p_+^{\mathrm{stat}}}{\delta\sigma_+^{\mathrm{stat}}}\right|_{\omega=0,\; H_{0,+} = Q_\ell^2(r/M-1)},
\tag{5.3}
$$
*where $Q_\ell^2$ is the unique exterior static Schwarzschild perturbation decaying at $r \to \infty$. Furthermore:*
1. **Exact Photon-Sphere Sign-Flip Theorem:** *At $R = 3M$, $c_{s,\mathrm{crit}}^2(\ell, 3M) \equiv 0$ **identically for all $\ell \ge 2$**; inside the photon sphere ($2M < R < 3M$), $c_{s,\mathrm{crit}}^2(\ell, R/M) > 0$ strictly (decreasing monotonically in $\ell$); outside the photon sphere ($R > 3M$), $c_{s,\mathrm{crit}}^2(\ell, R/M) < 0$ strictly.*
2. **Large-$\ell$ Asymptotics:** *$c_{s,\mathrm{crit}}^2(\ell, R/M) \sim \dfrac{3M/R - 1}{2\sqrt{1 - 2M/R}}\,\dfrac{1}{\ell}$ as $\ell \to \infty$.*
3. **Buchdahl Threshold ($R = \frac{9}{4}M$):** *The most unstable multipole is the quadrupole $\ell = 2$, with exact threshold*
   $$
   c_{s,\mathrm{crit}}^2\!\left(2, \tfrac{9}{4}M\right) = 0.2817541892,
   \tag{5.4}
   $$
   *followed by $c_{s,\mathrm{crit}}^2(3) = 0.1900414479$, $c_{s,\mathrm{crit}}^2(4) = 0.1415686301$, $c_{s,\mathrm{crit}}^2(5) = 0.1121224934$, $c_{s,\mathrm{crit}}^2(6) = 0.0925204175$, $c_{s,\mathrm{crit}}^2(10) = 0.0539216901$.*
4. **Critical Compactnesses for Nonradial Stability:** *A radiation-gas shell ($c_s^2 = \frac{1}{2}$) becomes $\ell = 2$ unstable below $(R/M)_{\mathrm{rad}} = 2.15142397$ ($M/R > 0.464808$); **every** causal barotropic shell ($c_s^2 \le 1$) is $\ell = 2$ unstable below $(R/M)_{\mathrm{caus},2} = 2.07742430$ ($M/R > 0.481365$) and $\ell = 3$ unstable below $(R/M)_{\mathrm{caus},3} = 2.04667452$ ($M/R > 0.488597$).*

### Proof of the Photon-Sphere Sign-Flip Theorem

Setting $\omega = 0$ and $\Pi_{\mathrm{pol}} = 0$ in the exact Codazzi momentum equation (2.7) gives static hydrostatic balance on the shell:
$$
\delta p_+^{\mathrm{stat}} = \frac{1}{2}(\sigma_0 + p_0)\,H_{0,+}^{\mathrm{stat}}(R).
\tag{5.5}
$$
At $kR \to \infty$, Eq. (1.2) reduces to $\sigma_0 + p_0 = \frac{3M/R - 1}{8\pi R\sqrt{1 - 2M/R}}$, which vanishes **identically** at the photon sphere $R = 3M$! Since $H_{0,+}^{\mathrm{stat}} = Q_\ell^2(r/M-1) > 0$ and $\delta\sigma_+^{\mathrm{stat}} > 0$ remain strictly nonzero and finite for all $R > 2M$ and $\ell \ge 2$, Eq. (5.5) forces $\delta p_+^{\mathrm{stat}} \equiv 0$ at $R = 3M$, whence $c_{s,\mathrm{crit}}^2(\ell, 3M) \equiv 0$ for all $\ell \ge 2$, with sign equal to $\operatorname{sgn}(3M/R - 1)$! At large $\ell$, $K'_+/H_{0,+} \sim -\frac{\ell}{R\sqrt{f_0}}$ gives $\delta\sigma_+^{\mathrm{stat}} \sim \frac{\ell}{8\pi R} H_{0,+}^{\mathrm{stat}}$, so $c_{s,\mathrm{crit}}^2 = \frac{\delta p_+^{\mathrm{stat}}}{\delta\sigma_+^{\mathrm{stat}}} \sim \frac{3M/R - 1}{2\sqrt{1-2M/R}}\frac{1}{\ell}$. $\square$

### Physical Consequences of Theorem 3

- **Catastrophic instability of the pure-tension perturbation ansatz $\delta p = -\delta\sigma$ (`arXiv:2405.08062`, `arXiv:2606.13014`):** Since $c_s^2 = -1 < 0 < c_{s,\mathrm{crit}}^2(\ell)$, **every** multipole $\ell \ge 2$ possesses a rapidly growing purely imaginary mode (Check 8 of `verify_all.py`: $\omega_2 = 0.42626i$, $\omega_3 = 0.56707i$, $\omega_5 = 0.85617i$, $\omega_{10} = 1.59020i$, approaching $\frac{4}{27M}\ell$ at large $\ell$). Positive static Love numbers $k_\ell^E > 0$ do NOT imply dynamical stability: the sign of $k_\ell^E$ flips at each static pole $c_s^2 = c_{s,\mathrm{crit}}^2(\ell)$ and is positive for $c_s^2 < c_{s,\mathrm{crit}}^2(\ell)$!
- **Full nonradial stability of the frozen-brane ($j^a = 0$) radiation shell:** For $j^a = 0$, $\delta\rho_\tau = 0$ and $c_s^2 = \frac{1}{2} > c_{s,\mathrm{crit}}^2(2, \frac{9}{4}M) = 0.281754$. Check 7 confirms $N_{\mathrm{UHP}} = 0$ across all $\ell = 2, 3, 5, 10$ (both inviscid and with arbitrary $\zeta, \eta, \mu > 0$). This provides the exact dynamical verification of Danielsson & Giri's thermodynamic entropy-maximum proof for nonradial deformations (`arXiv:2612.06195` App. D.5).

---

## 6. Theorem 4: Classification of Brane–Matter Energy Exchange $(\alpha, \beta, \tau_u)$ and Viscous Stabilization $(\zeta, \eta)$

Substituting the holographic identities (5.2) and Eq. (2.8) into the constitutive closure (2.11)–(2.12) at Buchdahl equilibrium $R = \frac{9}{4}M$, $kR \to \infty$ ($\rho_{g0} = \frac{1}{12\pi R}$, $a_{R0} = \frac{4}{3R}$, $\sigma_0 + p_0 = \frac{1}{8\pi R}$, $s_+ = \frac{1}{3}$) yields a complete analytical classification of all three covariant energy-exchange prescriptions.

### 6.1 Fluid-Expansion Exchange (`dlp_theta`, $F_{\mathrm{pert}} = -\delta\sigma/(\sigma_0+p_0)$)

With $\alpha_{\mathrm{eff}}(\omega) \equiv \frac{\alpha}{1 - i\omega\tau_u/s_+}$ and $y \equiv \omega\tau_u/s_+ = 3\omega\tau_u$, Eqs. (2.11)–(2.12) reduce **identically for all $(\ell, \omega)$** to an exact frequency-dependent effective sound speed squared:
$$
\frac{\delta p}{\delta\sigma} = c_{\mathrm{eff}}^2(\omega) - i\omega\,\frac{\zeta}{s_+(\sigma_0+p_0)},
\qquad
c_{\mathrm{eff}}^2(\omega) = \frac{4 - 12\beta + 9\alpha_{\mathrm{eff}}(\omega)}{2\big(4 - 9\alpha_{\mathrm{eff}}(\omega)\big)}.
\tag{6.1}
$$

**Theorem 4A (Fluid-Expansion Exchange & Bulk-Viscosity Threshold).** *Under `dlp_theta` exchange at $R = \frac{9}{4}M$, $kR \to \infty$:*
1. **Instantaneous exchange ($\tau_u = 0, \zeta = 0$):**
   - *Throughout the ENTIRE radially stable wedge ($\alpha < \frac{4}{9}$, $6\alpha - \beta > 2$), $c_{\mathrm{eff}}^2 = \frac{4 - 12\beta + 9\alpha}{2(4 - 9\alpha)} > \frac{7}{2} > c_{s,\mathrm{crit}}^2(2) = 0.281754$, so **zero nonradial growing modes exist** for any $\ell \ge 2$ (though tangential acoustic waves are superluminal, $c_{\mathrm{eff}}^2 > 1$).*
   - *Whenever $\alpha > \frac{4}{9}$ with $4 - 12\beta + 9\alpha > 0$ (e.g. canonical $\alpha = \beta = 1$, $c_{\mathrm{eff}}^2 = -0.1$), $c_{\mathrm{eff}}^2 < 0$ produces a **tachyonic growing mode at every $\ell \ge 2$** ($\omega_2 = 0.2308i$, $\omega_3 = 0.2781i$, $\omega_5 = 0.3721i$, $\omega_{10} = 0.6058i$).*
2. **Finite-rate Unruh relaxation ($\tau_u > 0$) — Relaxational Anti-Damping Overstability:**
   *For any real frequency $\omega > 0$, taking the imaginary part of Eq. (6.1) (verified symbolically in Check 3d of `verify_all.py`) yields*
   $$
   \operatorname{Im}\!\left(\frac{\delta p}{\delta\sigma}\right) = \frac{18\alpha(2 - 3\beta)\,y}{(4 - 9\alpha)^2 + 16 y^2} - 54\pi M\zeta\omega, \qquad y = \frac{\omega\tau_u}{s_+}.
   \tag{6.2}
   $$
   *Throughout the radially stable region with $\alpha > 0$ (where $2 - 3\beta > 2 - 3(6\alpha - 2) = 8 - 18\alpha > 0$ automatically since $\alpha < \frac{4}{9}$!), the exchange term is **strictly positive** — acting as a **negative effective bulk viscosity** (relaxational anti-damping) that drives oscillatory growing modes ($\operatorname{Re}\omega \neq 0, \operatorname{Im}\omega > 0$) in an inviscid shell ($\zeta = 0$) across ALL $\ell \ge 2$ (exciting both fundamental acoustic modes and photon-sphere-trapped overtones: e.g. Case B $\alpha = \frac{1}{3}, \beta = -\frac{1}{3}, \tau_u = 0.5M$ has $N_{\mathrm{UHP}} = 2, 2, 4, 4$ at $\ell = 2, 3, 5, 10$, with exact roots $\omega_2 = \pm 0.4891 + 0.1489i$ and $\omega_5 \in \{\pm 0.9198 + 0.2208i,\; \pm 0.9559 + 0.0147i\}$).*
3. **Exact Bulk-Viscosity Stabilization Criterion:**
   *Setting $\operatorname{Im}(\delta p/\delta\sigma) = 0$ in Eq. (6.2) gives the exact marginal stabilization threshold at frequency $\omega_R$ (and exact universal sufficient bound across ALL $\ell \ge 2$):*
   $$
   \zeta > \zeta_{\mathrm{crit}}(\omega_R) = \frac{\alpha(2 - 3\beta)\,\tau_u}{4\pi M\left(4 - 9\alpha + \dfrac{4\omega_R^2\tau_u^2}{f_0}\right)} \;\le\; \zeta_{\mathrm{crit}}^{\max} \equiv \frac{\alpha(2 - 3\beta)}{4\pi M(4 - 9\alpha)}\,\tau_u.
   \tag{6.3}
   $$
   *Check 8 of `verify_all.py` verifies Eq. (6.3) against exact numerical marginal crossings for Case B ($\tau_u = 0.5M$, $\zeta_{\mathrm{crit}}^{\max} = 0.039789$): $\zeta_{\mathrm{crit}}(\ell)$ lies strictly below $\zeta_{\mathrm{crit}}(\omega_R)$ at low $\ell$ due to positive GW radiation damping ($\ell = 2$: `0.010129` vs `0.010891`; $\ell = 5$: `0.004895` vs `0.004923`) and converges to Eq. (6.3) to $3\times 10^{-9}$ at high $\ell$ ($\ell = 10$: `0.001670`, err $2.5\times 10^{-7}$; $\ell = 20$: `0.000481`, err $3.3\times 10^{-9}$; $\ell = 40$: `0.000126`, err $3.0\times 10^{-9}$). For `arXiv:2109.09814` fiducial Case B ($\tau_u = 2\times 10^{-6}M, \zeta = 0.1$), $\zeta_{\mathrm{crit}}^{\max} = 1.59\times 10^{-7} \ll 0.1$, proving **simultaneous radial and nonradial stability**! At $\alpha = 0$ (pure area-expansion exchange, $\beta < -2$), $\zeta_{\mathrm{crit}}^{\max} \equiv 0$, so even an inviscid shell is unconditionally stable.*
4. **Inability of Shear Viscosity $\eta$ Alone to Quench Relaxational Anti-Damping:**
   *In contrast to bulk viscosity $\zeta$, shear viscosity $\eta$ enters only through tangential velocity gradients $\sigma_{AB} \propto v_{\mathrm{pol}}$. As $\eta \to \infty$, the traceless junction condition $\delta r_+/s_+ = -16\pi\eta v_{\mathrm{pol}}$ freezes tangential sliding ($v_{\mathrm{pol}} \sim O(1/\eta) \to 0$), so shear dissipation $\propto \eta|v_{\mathrm{pol}}|^2 \sim O(1/\eta) \to 0$ vanishes while isotropic area breathing ($\gamma_A$) remains anti-damped. Check 7–8 confirm Case B ($\tau_u = 0.5M, \zeta = 0$) remains unstable at $\eta = 0.20$ ($\omega_2 = \pm 0.5348 + 0.0648i$) AND $\eta = 0.50$ ($\omega_2 = \pm 0.5357 + 0.0612i$, $\omega_5 = \pm 0.9957 + 0.0262i$, $N_{\mathrm{UHP}} = 2$ for all $\ell = 2, 3, 5, 10$).*

### 6.2 Geometric-Area Exchange (`dlp_area`, $F_{\mathrm{pert}} = \gamma_A$)

**Theorem 4B (Geometric-Area Exchange — Radiative Overstability & Subluminal Window).** *Under `dlp_area` exchange ($\tau_u = 0, \zeta = \eta = 0$) at $R = \frac{9}{4}M$, $kR \to \infty$:*
1. *In the eikonal limit $\ell \to \infty$, the $\beta\gamma_A$ term is $O(\ell^{-1})$ subleading relative to $\delta\sigma, \delta p = O(\ell^2)$, giving effective sound speed squared $c_{\mathrm{eff,area}}^2 = \frac{4 + 9\alpha}{2(4 - 9\alpha)}$ (independent of $\beta$ at leading order), which is subluminal ($c_{\mathrm{eff,area}}^2 \le 1$) iff $\alpha \le \frac{4}{27}$ and superluminal iff $\frac{4}{27} < \alpha < \frac{4}{9}$.*
2. **Superluminal Radiative Overstability:** *Whenever $\frac{4}{27} < \alpha < \frac{4}{9}$ ($c_{\mathrm{eff,area}}^2 > 1$), the exterior wavevector $q = \sqrt{f_0 - \Omega_0^2} = -i\sqrt{\Omega_0^2 - f_0}$ is purely imaginary (radiating GWs to $\mathcal{I}^+$), shifting $\gamma_A$ by $\pi/2$ in phase relative to $\delta\sigma$ and yielding an $O(\ell^0)$ growth rate*
   $$
   \operatorname{Im}\omega_\ell \approx +\frac{\beta}{9(4 - 9\alpha)\Omega_0\sqrt{\Omega_0^2 - 1/9}\,R} \qquad \left(\Omega_0^2 = c_{\mathrm{eff,area}}^2 f_0 > f_0\right).
   \tag{6.4}
   $$
   *Thus **$\beta > 0$ drives oscillatory instability across ALL $\ell \ge 2$ even at $\tau_u = 0$** (e.g. `arXiv:2109.09814` Case A, $\alpha = 0.4, \beta = 0.1$: $N_{\mathrm{UHP}} = 2$ for $\ell = 2, 3, 5, 10$ with $\omega_2 = \pm 1.1592 + 0.0090i$, $\omega_5 = \pm 2.5199 + 0.0084i$, consistent with Eq. (6.4) predicting $\operatorname{Im}\omega_\ell \approx 0.0124$, and quenchable by bulk viscosity $\zeta = 0.2$), whereas $\beta < 0$ (Case B, DG21) damps the superluminal acoustic wave ($N_{\mathrm{UHP}} = 0$).*
3. **Low-$\ell$ Monotonic Instability & Exact Subluminal Stable Triangle:** *Evaluating the static $\omega = 0$ zero-mode condition $(1 - \frac{9}{4}\alpha)c_{s,\mathrm{crit}}^2(\ell) - (\frac{1}{2} + \frac{9}{8}\alpha) - \beta\,r_K(\ell) = 0$ (with $r_K(2) = 0.408771$ from Check 6) gives the quadrupole stability boundary $\beta > \beta_{\mathrm{crit}}(\alpha) = -0.533908 - 4.30300\,\alpha$. Large negative $\beta < \beta_{\mathrm{crit}}(\alpha)$ (e.g. $\alpha = 0, \beta = -2.5$) triggers a purely imaginary low-$\ell$ instability ($N_{\mathrm{UHP}} = 1$ for $\ell = 2, 3, 5$). Intersecting $\beta_{\mathrm{crit}}(\alpha) < \beta < 6\alpha - 2$ with subluminality $\alpha \le \frac{4}{27}$ yields an exact razor-thin **simultaneously subluminal, radially stable, and nonradially stable triangle**:*
   $$
   0.142298 < \alpha \le \frac{4}{27} \approx 0.148148, \qquad -0.533908 - 4.30300\,\alpha < \beta < 6\alpha - 2,
   \tag{6.5}
   $$
   *verified at $(\alpha, \beta) = (0.146, -1.14)$ ($c_{\mathrm{eff}}^2 = 0.9907 < 1$, $6\alpha-\beta = 2.016 > 2$, $N_{\mathrm{UHP}} = 0$ across $\ell = 2, 3, 5, 10$ in Check 7).*

### 6.3 3D-Ricci-Scalar Exchange (`dg_ricci`, `arXiv:2110.10542`)

**Theorem 4C (3D-Ricci-Scalar Exchange — Exact Buchdahl-Line Collapse & Gauss Degeneracy).** *Under the covariant 3D-Ricci exchange law of `arXiv:2110.10542` Eq. (3.4) ($F_{\mathrm{pert}} = -\delta R^{(3)}/R^{(3)}_0$, $\tau_u = 0, \zeta = \eta = 0$), the exact holographic identity (5.2) collapses Eq. (2.11)–(2.12) **identically for all $\ell \ge 2$ and all $\omega \in \mathbb{C}$** at $kR \to \infty$ to a barotropic law with effective sound speed squared (verified symbolically in Check 3e):*
$$
(4 + 4\beta - 9\alpha)\,\delta p = \frac{1}{2}(4 + 9\alpha + 16\beta)\,\delta\sigma + O\!\left(\frac{1}{kR}\right)
\quad \Longrightarrow \quad
c_{\mathrm{eff,Ricci}}^2 = \frac{4 + 9\alpha + 16\beta}{2(4 + 4\beta - 9\alpha)}.
\tag{6.6}
$$
*Consequently:*
1. **Catastrophic instability along the Buchdahl accretion line:** *Along the entire Buchdahl accretion line $\alpha = \beta + \frac{2}{3}$ of `arXiv:2109.09814` and `arXiv:2110.10542` (for every $\alpha \neq \frac{4}{15}$),*
   $$
   c_{\mathrm{eff,Ricci}}^2\Big|_{\beta = \alpha - 2/3} = \frac{25(\alpha - 4/15)}{-10(\alpha - 4/15)} = -\frac{5}{2} < 0 \qquad \text{IDENTICALLY!}
   \tag{6.7}
   $$
   *Hence every point on the Buchdahl accretion line except $(\frac{4}{15}, -\frac{2}{5})$ — including Case B $(\frac{1}{3}, -\frac{1}{3})$ — is **catastrophically unstable at every $\ell \ge 2$** (Check 8: $\omega_2 = 0.63144i$, $\omega_3 = 0.85670i$, $\omega_5 = 1.31680i$, $\omega_{10} = 2.48068i$).*
2. **Exact $0/0$ Gauss degeneracy at Danielsson–Giri's unique point $(\alpha, \beta) = (\frac{4}{15}, -\frac{2}{5})$:** *Both numerator and denominator of Eq. (6.6) vanish identically at $(\frac{4}{15}, -\frac{2}{5})$! Thus at $O(1)$ the constitutive relation degenerates into the normal Gauss identity itself, leaving nonradial dynamics governed solely by subleading $O(1/kR)$ stiff-matter and interior $\mathrm{AdS}_4$ terms. Check 9 confirms **zero purely imaginary growing modes** at $k = 10, 100, 1000$ for $\ell = 2, 3, 5$.*
3. **Off-line stable & subluminal regions:** *Away from the tachyonic wedge between $\beta = -\frac{4+9\alpha}{16}$ and $\beta = \frac{9\alpha-4}{4}$, `dg_ricci` is nonradially stable (e.g. Case A $(0.4, 0.1)$ has $c_{\mathrm{eff,Ricci}}^2 = +5.75$; pure Ricci $(0, -2.5)$ has $c_{\mathrm{eff,Ricci}}^2 = +3.0$; and the wedge $\alpha \in (\frac{4}{15}, \frac{4}{9})$, $\frac{4-27\alpha}{8} \le \beta < \frac{9\alpha-4}{4}$ is **strictly subluminal, radially stable, and nonradially stable**, verified at $(\frac{1}{3}, -\frac{1}{2})$ where $c_{\mathrm{eff,Ricci}}^2 = +\frac{1}{2}$ and $N_{\mathrm{UHP}} = 0$ across $\ell = 2, 3, 5, 10$ in Check 7).*

---

## 7. Summary of Independent Symbolic & Numerical Verification

All theorems, identities, stability boundaries, and UHP spectra above are independently verified by the self-contained script `verify_all.py` (recorded verbatim in `verification_output.txt`), covering 9 independent checks:

| Check | Scope & Method | Key Verified Outcome |
|---|---|---|
| **1** | SymPy first-principles background, two-sided linearized Codazzi/Gauss conservation ($\Pi_{\mathrm{pol}} \neq 0$), and 3D covariant shear tensors | Exact `0` residual on all identities; exact $k_{\mathrm{warp}}^2 M^2 = \frac{10\sqrt{97}-22}{729}$; $h_0$ cancels identically in $\sigma_{\theta\phi}^{\mathrm{ax}}$ |
| **2** | SymPy finite-$kR$ axial viscoelastic energy proof (Theorem 1) | Exact complete-the-square + positive-definite $-\operatorname{Im}(\omega^*\mathcal{B}_{\mathrm{fin}}) \ge 0$ with $C_{\mathrm{eff}} > 0$ for all $\ell \ge 2, R > 2M, k \ge 0, \eta \ge 0, \mu \ge 0$ |
| **3** | SymPy holographic $kR \to \infty$ identities, finite-$kR$ eikonal determinant factorization, $\zeta_{\mathrm{crit}}(\omega)$, and `dg_ricci` collapse | Exact `0` on $\delta a_R$, $\delta R^{(3)}$, $\mathcal{D}_{\mathrm{eik}}$ factorization (Eq. 4.1), Eq. (6.3), and $c_{\mathrm{eff,Ricci}}^2 \equiv -\frac{5}{2}$ on Buchdahl line |
| **4** | Cross-check vs `2109.09814` ($\ell=0$), `2606.13014` ($k_\ell^E, k_\ell^B$, $\ell=2..6$), and independent `DOP853` ODE solver | Exact $\ell=0$ stability inequalities & Routh–Hurwitz; $k_\ell^E, k_\ell^B$ match to $< 4\times 10^{-9}$; CN+Romberg vs `DOP853` $2.56\times 10^{-7}$ |
| **5** | Finite-$kR$ warping onset $k_{\mathrm{crit}}^2(\ell)$ up to $\ell = 41$ via Miller backward interior $\mathrm{AdS}_4$ recursion | $\ell = 41$ threshold `0.101291` matches `2606.13014` Fig. 5; frozen radiation quadrupole threshold `0.188562` $> k_{\mathrm{warp}}^2 M^2$ |
| **6** | 25-digit `mpmath` $c_{s,\mathrm{crit}}^2(\ell, R/M)$ across $R/M \in [2.05, 10]$ | Exact $c_{s,\mathrm{crit}}^2(\ell, 3M) = 0$ ($<10^{-12}$); Buchdahl $c_{s,\mathrm{crit}}^2(2) = 0.2817541892$; $(R/M)_{\mathrm{rad}} = 2.151424$, $(R/M)_{\mathrm{caus},2} = 2.077424$ |
| **7** | Pole-free holomorphic UHP argument-principle winding across 27 shell-response models ($\ell = 2, 3, 5, 10$) | Every model gives exact integer $N_{\mathrm{UHP}}$ matching Theorems 3 & 4 (frozen stable; pure-tension/Canon/Ricci-Case-B unstable; Case B $\tau_u=0.5$ stabilized by $\zeta=0.05$ but NOT by $\eta=0.50$; `dlp_area` Case A overstable; subluminal triangles stable) |
| **8** | Quadtree UHP root finder + exact $\zeta_{\mathrm{crit}}(\ell)$ up to $\ell = 40$ | Exact purely imaginary & oscillatory UHP roots; $\zeta_{\mathrm{crit}}(\ell)$ matches Eq. (6.3) to $3.0\times 10^{-9}$ at $\ell = 40$ |
| **9** | Finite-$kR$ `dg_ricci` at $(\frac{4}{15}, -\frac{2}{5})$ ($k=10..1000$) + axial viscoelastic UHP winding ($\ell = 2, 3, 5$) | Zero purely imaginary roots at degenerate point; $N_{\mathrm{UHP}} = 0$ across all inviscid/viscous/elastic axial shells |

---

## Verified Sources

Every reference listed below was directly opened and read in full or in relevant sections during this investigation:

1. U. Danielsson, G. Dibitetto, and S. Giri, *Black holes as bubbles of AdS*, JHEP **09** (2017) 059, `https://arxiv.org/abs/1705.10172`.
2. U. Danielsson, L. Lehner, and F. Pretorius, *Dynamics and Observational Signatures of Shell-like Black Hole Mimickers*, Phys. Rev. D **104**, 124011 (2021), `https://arxiv.org/abs/2109.09814`.
3. U. Danielsson and S. Giri, *Re-examining the stability of rotating horizonless black shells mimicking Kerr black holes*, Phys. Rev. D **104**, 124086 (2021), `https://arxiv.org/abs/2110.10542`.
4. H. Yang, B. Bonga, and Z. Pan, *Dynamical Instability of Self-Gravitating Membranes*, Phys. Rev. Lett. **130**, 011402 (2023), `https://arxiv.org/abs/2207.13754`.
5. S. Giri, U. Danielsson, L. Lehner, and F. Pretorius, *Exploring Black Hole Mimickers: Electromagnetic and Gravitational Signatures of AdS Black Shells*, Phys. Rev. D **111**, 024007 (2025), `https://arxiv.org/abs/2405.08062`.
6. *Black Holes Inside and Out 2024* (Proceedings, F. Pretorius contribution on AdS black shells), `https://arxiv.org/abs/2410.14414`.
7. G. Chen, Y. Tian, and H. Zhang, *Tidal Love numbers and the dynamical instability of AdS bubbles*, `https://arxiv.org/abs/2606.13014`.
8. U. Danielsson and S. Giri, *A rotating black-hole mimicker at all spins: the black shell, its thermodynamics and its electromagnetic observables*, `https://arxiv.org/abs/2612.06195`.
9. P. Pani, E. Berti, V. Cardoso, Y. Chen, and R. Norte, *Gravitational wave signatures of the absence of an event horizon*, Phys. Rev. D **80**, 124047 (2009), `https://arxiv.org/abs/0909.0287`.
10. V. Cardoso and F. Duque, *Environmental effects in gravitational-wave physics: tidal deformability of black holes immersed in matter*, Phys. Rev. D **101**, 064028 (2020), `https://arxiv.org/abs/1912.07616`.
11. K. Martel and E. Poisson, *Gravitational perturbations of the Schwarzschild spacetime: A practical covariant and gauge-invariant formalism*, Phys. Rev. D **71**, 104003 (2005), `https://arxiv.org/abs/gr-qc/0502028`.
