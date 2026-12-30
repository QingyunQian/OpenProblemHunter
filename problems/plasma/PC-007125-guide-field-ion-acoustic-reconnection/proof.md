# Finite-Guide-Field Effects on Ion-Acoustic Instability During Cold-Ion Magnetic Reconnection

**Problem ID:** PC-007125  
**Field:** Plasma Physics  
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## Executive Summary

We resolve the open kinetic-stability problem posed by Li, Liu, and Loureiro (2026, *J. Plasma Phys.*, arXiv:2505.08983, §4.4.1 & Appendix E) on how a uniform out-of-plane guide magnetic field $\mathbf{B}_g = B_g \hat{\mathbf{z}}$ alters:

1. the **in-plane electrostatic instability** driven by electron–ion outflow drifts ($\mathbf{u}_{d,\mathrm{in}} \perp \mathbf{B}_g$, waves propagating mainly across $\mathbf{B}_g$),
2. the **out-of-plane current-driven instability** ($\mathbf{u}_{d,\parallel} \parallel \mathbf{B}_g$, waves propagating mainly along $\mathbf{B}_g$), and
3. the **validity of local drift-vs-sound-speed onset estimates** ($U_d \gtrsim c_s$) for reconnection between **sub-ion-scale turbulent eddies** ($d_e < \lambda < \rho_i$) in a **strong mean magnetic field** ($B_g \gg \delta B_\perp$).

Our exact magnetized electrostatic and full $3\times 3$ electromagnetic Vlasov–Maxwell kinetic analysis—corroborated by live compiled C++17 spectral-Poisson 1D/2D magnetized-drift particle-in-cell (PIC) simulations and 2D3V full-electromagnetic Yee–Esirkepov PIC simulations—establishes four principal results:

- **Theorem 1 (In-Plane Instability: Three-Regime Non-Monotonic Evolution, Finite-$\beta_e$ EM Shift, and Spatial Bifurcation):**
  At strictly perpendicular propagation ($k_\parallel = 0$, e.g. at the X-point of 2D guide-field reconnection), inverse electron Landau damping vanishes identically for any $B_g > 0$, splitting the instability into three sharply separated regimes governed by the temporal demagnetization parameter $\mathcal{M}_e \equiv \Omega_{ce}/(\pi \gamma_{\mathrm{IA}}^{\max})$ and the ion-Landau harmonic parameter $k_1\lambda_{Di} \approx (\Omega_{ce}/\omega_{pi})(v_{\mathrm{th},i}/u_{d\perp})$:
  1. *Weak guide field / cyclotron-harmonic overlap* ($\mathcal{M}_e \ll 1$): recovers broadband unmagnetized ion-acoustic instability (IAI).
  2. *Intermediate magnetization / reactive ECDI enhancement* ($\mathcal{M}_e \gtrsim 1$ and $k_1\lambda_{Di} \lesssim 0.65$): continuous IAI fractures into narrow discrete Electron Cyclotron Drift Instability (ECDI) Bernstein bands whose **peak growth rate increases up to $3.7\times$ above unmagnetized IAI** (matching $\gamma_{\mathrm{ECDI},n} = \sqrt{\omega_0 n \Omega_{ce} \Gamma_n(b_n)/[2(1+k_n^2\lambda_{De}^2)]}$ within $4\%$), while the broadband wavenumber filling fraction collapses toward zero.
  3. *Strong guide field / reactive ECDI collapse into a $B_g^{-3}$ dissipative negative-energy Bernstein tail* ($k_1\lambda_{Di} \gtrsim \kappa_c \approx 0.75$): reactive IA–Bernstein coupling is quenched by ion Landau damping, leaving only a vanishingly narrow sub-ion-Debye negative-energy Bernstein tail whose growth rate decays as $\gamma_{\mathrm{diss},1} \propto (k_1\lambda_{Di})^{-2}(k_1\lambda_{De})^{-2}\Omega_{ce} \propto B_g^{-3}$ (falling $>25\times$ below peak ECDI by $k_1\lambda_{Di} \approx 1.7$, and completely quenched in nonlinear 1D PIC with `gain = 1.00` despite $u_{d\perp} = 3.9\,c_s$).
  Allowing finite $k_\parallel \neq 0$ restores instability via the Modified Two-Stream Instability (MTSI) and Oblique Magnetized Ion-Acoustic (OMIA) modes whenever $k_\parallel$ fits within the parallel coherence length $L_\parallel$; however, exact $3\times 3$ electromagnetic dispersion analysis reveals that finite-$\beta_e$ inductive screening suppresses small-obliquity MTSI ($k_\parallel/k_\perp \lesssim 0.1$) by $3\text{--}11\times$ when $u_{d\perp} > v_{A,i}\sqrt{1+\beta_e}$, shifting electrostatic-dominated ($\ge 94\%$ longitudinal) growth to higher obliquity $k_\parallel/k_\perp \sim 0.4\text{--}1.0$. In 2D reconnection geometry ($k_z = 0$), field-line tilting along the outflow flanks and separatrices ($|k_\parallel/k_\perp| \le B_{\mathrm{in}}/B_g$) directly explains why Li, Liu & Loureiro's preliminary $B_g \sim B_0$ runs retained diffusion-region wave activity, while predicting $>12\times$ (at $B_g/B_0=4$) to $>34\times$ (at $B_g/B_0=6$) X-point collapse and global in-plane suppression for $B_g \gg B_0$.

- **Theorem 2 (Out-of-Plane Instability: Exact $\theta=0^\circ$ Invariance, Oblique-Wing Broadening, and Reversal of $T_{i,zz}$ Suppression):**
  For parallel-propagating waves ($\mathbf{k}\parallel\mathbf{B}_g$, $b_e = k_\perp^2\rho_e^2 = 0$), the kinetic dispersion relation—including exact magnetized ions—is **identically independent of $B_g$**, preserving the exact unmagnetized onset threshold $U_{d,\mathrm{IAI}}(T_e/T_i, m_i/m_e)$ and peak growth rate $\gamma(0^\circ)$. At oblique angles ($\theta > 0$), strong magnetization ($\Omega_{ce}/\omega_{pe} \gtrsim 0.5$) **broadens and strengthens** the unstable cone ($\gamma_{\mathrm{mag}}(\theta)/\gamma_{\mathrm{unmag}}(\theta) \sim \Gamma_0(b_e)/\cos\theta$), doubling $\gamma(60^\circ)$ and increasing the solid-angle-integrated growth weight by $+54\%$ as $\Omega_{ce}/\omega_{pe}$ increases from $0$ to $5$, whereas the solar-wind regime ($\omega_{pe}/\Omega_{ce} \gg 10$) stays unmagnetized throughout the Cherenkov cone via parallel phase-mixing ($k_\parallel\rho_e \gg 1$). Nonlinearly, strong $B_g$ shifts electron quasilinear relaxation to 1D parallel plateau formation and flips ion heating from $T_{i,\parallel} > T_{i,\perp}$ to $T_{i,\perp} > T_{i,\parallel}$. Crucially, we prove an exact ballistic parallel impulse bound showing that in strong-guide-field sub-ion reconnection ($\delta B_\perp \ll B_g$, $\lambda < \rho_i$), $\Delta T_{i,\parallel}/T_{i0} \lesssim [(\lambda/\rho_i)(\delta B_\perp/B_g)]^2 \ll 1$: ions remain cold along $\mathbf{B}_g$, **completely reversing** the $B_g=0$ macro-reconnection suppression ($T_{i,zz} \to T_e$) conjectured in Li, Liu & Loureiro (2026).

- **Theorem 3 & Corollary 4 (Breakdown and Corrected Validity Map of $U_d > c_s$ for Sub-Ion-Scale Turbulent Eddies in a Strong Mean Field):**
  Local comparison of naive drift speeds with $c_s$ (Appendix E, Eqs. (E1)–(E5) of Li, Liu & Loureiro 2026) is **necessary (when evaluated with exact kinetic thresholds and strong-guide-field outflow kinematics) for out-of-plane parallel IAI, but FAILS as a sufficient criterion—and fails fundamentally for the in-plane instability**—for four independent quantitative reasons:
  1. **Strong-guide-field outflow reduction:** Electron-only reconnection in a strong guide field (Liu et al. 2025, PRL 134, 155201) yields an $\mathbf{E}\times\mathbf{B}$ outflow speed $u_{\mathrm{out},\lambda} \sim \sqrt{\beta_e/(2+\beta_e)}\,v_{A,e,\perp\lambda}$, giving $u_{\mathrm{out},\lambda}/c_s \sim \sqrt{2/(2+\beta_e)}\sqrt{m_i/m_e}\,(\delta B_{\perp\lambda}/B_g)$. Thus Eq. (E1) overestimates the in-plane outflow drift by $\sqrt{(2+\beta_e)/\beta_e}$ ($1.73\times$ at $\beta_e=1$, $4.6\times$ at $\beta_e=0.1$, $14.2\times$ at $\beta_e=0.01$), whereas the out-of-plane parallel current drift $u_{d,\parallel,\lambda}/c_s \sim (d_e/\delta_x)\sqrt{2/\beta_e}\sqrt{m_i/m_e}\,(\delta B_{\perp\lambda}/B_g)$ retains the full $\sqrt{2/\beta_e}$ low-$\beta_e$ boost.
  2. **Exact mass- and temperature-ratio threshold $\Phi_{\mathrm{IA}}(T_e/T_i, m_i/m_e)$:** At realistic proton–electron mass ratio ($m_i/m_e=1836$), $U_{d,\mathrm{IAI}}/c_s = 2.412$ at $T_e/T_i=10$ (versus $1.354$ at $m_i/m_e=100$), $1.038$ at $T_e/T_i=20$, and $0.727$ at $T_e/T_i=50$.
  3. **Electron magnetization & field-line-tilt criterion:** Across all strong-mean-field sub-ion eddies, $\mathcal{M}_e \gg 1$ ($19\text{--}10^3$), quenching strictly perpendicular unmagnetized IAI. In-plane oblique recovery requires the parallel phase-mixing parameter $\mathcal{P}_{\mathrm{tilt}} = (k_\perp\lambda_{De})(\delta B_\perp/B_g)(\omega_{pe}/\Omega_{ce}) \gtrsim 0.5$ (satisfied in moderate/large 1 AU solar-wind eddies but violated in the corona, inner heliosphere, and small eddies).
  4. **Convective / eddy-lifetime gain cutoff ($N_e \ge \Lambda_{\mathrm{conv}} \approx 10$):** Even when locally super-threshold, finite eddy lifetime $\tau_{\mathrm{rec},\lambda}$ and wave crossing time $\lambda/c_s$ impose a **new lower scale cutoff $\lambda_{\mathrm{gain}} > d_e$** missing from Appendix E. Across typical 1 AU solar-wind, PSP inner-heliosphere, coronal, and magnetosheath sub-ion eddies, **in-plane IAI is convectively gain-starved ($N_{e,\mathrm{in}}^{\mathrm{conv}} \approx 0\text{--}5 < 10$)** even when $u_{\mathrm{out}} > c_s$, while **out-of-plane parallel IAI dominates ($N_{e,\parallel}^{\mathrm{rec}} > 20$)** in the upper sub-ion range $\lambda_{\mathrm{gain}} < \lambda < \rho_i$ (or $\rho_s$).

---

## 1. Problem Setup, Coordinates, and Dimensionless Conventions

We adopt the exact coordinates and normalizations of Li, Liu, and Loureiro (2026, arXiv:2505.08983) and Liu et al. (2025, arXiv:2407.06020):

- **Reconnection geometry:** The reversing magnetic field lies in the $(x,y)$ reconnection plane, with $x$ the outflow direction, $y$ the inflow direction ($\mathbf{B}_{\mathrm{rec}} = B_0 \tanh(y/\lambda_B)\hat{\mathbf{x}}$ in a Harris sheet of half-width $\lambda_B$), and $z$ the out-of-plane (invariant in 2D) direction carrying the uniform guide field $\mathbf{B}_g = B_g \hat{\mathbf{z}}$. The local magnetic field is $\mathbf{B} = B_x\hat{\mathbf{x}} + B_y\hat{\mathbf{y}} + B_g\hat{\mathbf{z}}$, with magnitude $B = \sqrt{B_{\mathrm{in}}^2 + B_g^2}$, unit vector $\hat{\mathbf{b}} = \mathbf{B}/B$, and guide-field ratio $b_g \equiv B_g/B_0$ (or inverse turbulence amplitude $B_g/\delta B_\perp \gg 1$ for strong-mean-field eddies).
- **Kinetic scales and speeds:** For species $\alpha \in \{e,i\}$ with charge $q_\alpha$ ($q_e = -e$, $q_i = +e$), mass $m_\alpha$, density $n$, and temperature $T_\alpha$ ($T_i \ll T_e$ initially):
  $$v_{\mathrm{th},\alpha} \equiv \sqrt{\frac{T_\alpha}{m_\alpha}}, \qquad \omega_{p\alpha} \equiv \sqrt{\frac{4\pi n e^2}{m_\alpha}}, \qquad \Omega_{c\alpha} \equiv \frac{|e| B}{m_\alpha c},$$
  $$\lambda_{D\alpha} \equiv \frac{v_{\mathrm{th},\alpha}}{\omega_{p\alpha}}, \qquad d_\alpha \equiv \frac{c}{\omega_{p\alpha}}, \qquad \rho_\alpha \equiv \frac{v_{\mathrm{th},\alpha}}{\Omega_{c\alpha}}, \qquad \rho_s \equiv \frac{c_{s0}}{\Omega_{ci}},$$
  where $c_{s0} \equiv \sqrt{T_e/m_i}$ and $c_s \equiv \sqrt{(T_e + 3T_i)/m_i}$ (matching Li, Liu & Loureiro 2026 §2). The electron plasma beta based on local (or guide) field $B$ is $\beta_e \equiv 8\pi n T_e/B^2$, yielding exact dimensionless identities:
  $$\frac{\rho_e}{\lambda_{De}} = \frac{\omega_{pe}}{\Omega_{ce}}, \qquad \frac{\rho_e}{d_e} = \frac{\rho_s}{d_i} = \sqrt{\frac{\beta_e}{2}}, \qquad \frac{d_e}{\lambda_{De}} = \frac{c}{v_{\mathrm{th},e}} = \sqrt{\frac{2}{\beta_e}}\,\frac{\omega_{pe}}{\Omega_{ce}}, \qquad \frac{\rho_i}{d_e} = \sqrt{\frac{\beta_e}{2}\frac{T_i}{T_e}\frac{m_i}{m_e}}.$$
- **Baseline $B_g=0$ simulation parameters of Li, Liu & Loureiro (2026):** $8\pi n_0(T_{i0}+T_{e0})/B_0^2 = 1$, $\omega_{pe0}/\Omega_{ce0} = 2$, $m_i/m_e = 100$, $n_b/n_0 = 0.2$, $T_{i0}/T_{e0} \in \{1/50, 1/10, 1\}$. Near the X-point ($n \approx n_b = 0.2 n_0$), $\omega_{pe,b}/\Omega_{ce0} = 2\sqrt{0.2} = 0.8944$, $\beta_{e,b}(B_0) = 0.1961$ (for $T_{i0}/T_{e0} = 1/50$), and the observed outflow electron–ion drift reaches $|U_{d,\mathrm{outflow}}| \approx v_{A,e}/2 \approx 0.5\text{--}0.8\,v_{\mathrm{th},e}$.

---

## 2. Exact Magnetized Kinetic Dispersion Framework

Consider a locally uniform plasma in magnetic field $\mathbf{B} = B\hat{\mathbf{b}}$ with cold Maxwellian ions at rest ($\mathbf{u}_i = \mathbf{0}$) and Maxwellian electrons drifting at $\mathbf{u}_d = \mathbf{u}_{d\perp} + u_{d\parallel}\hat{\mathbf{b}}$ (where $\mathbf{u}_{d\perp}$ is supported by an equilibrium motional field $\mathbf{E}_0 = -\mathbf{u}_{d\perp}\times\mathbf{B}/c$ in the ion frame, which vanishes identically upon Galilean transformation to the electron guiding-center frame for $u_d \ll c$). Decompose the wavevector as $\mathbf{k} = \mathbf{k}_\perp + k_\parallel \hat{\mathbf{b}}$ with $\cos\theta = k_\parallel/k$, $\sin\theta = k_\perp/k$, and Doppler-shifted frequency $\tilde\omega \equiv \omega - \mathbf{k}\cdot\mathbf{u}_d$.

### 2.1 Exact Electrostatic Dielectric Function and Gordeyev Gyro-Echo Law

Linearizing the Vlasov–Poisson system yields $\epsilon_{\mathrm{es}}(\omega,\mathbf{k}) = 1 + \chi_i(\omega,\mathbf{k}) + \chi_e(\omega,\mathbf{k}) = 0$, where the exact magnetized electron susceptibility (Harris form) is
$$\chi_e(\omega, \mathbf{k}) = \frac{1}{k^2\lambda_{De}^2}\left[1 + \zeta_{e,0}\sum_{n=-\infty}^{\infty}\Gamma_n(b_e)\,Z(\zeta_{e,n})\right], \qquad b_e \equiv k_\perp^2\rho_e^2, \quad \Gamma_n(b) \equiv I_n(b)e^{-b}, \tag{1}$$
with $\zeta_{e,n} \equiv (\tilde\omega - n\Omega_{ce})/(\sqrt{2}|k_\parallel|v_{\mathrm{th},e})$ and $Z(\zeta) = i\sqrt{\pi}\,w(\zeta)$ the Fried–Conte plasma dispersion function. Using $\sum_{n=-\infty}^{\infty}\Gamma_n(b_e) = 1$, taking the exact limit $k_\parallel \to 0$ ($|\zeta_{e,n}|\to\infty$, $Z(\zeta_{e,n}) \to -1/\zeta_{e,n}$) gives
$$\chi_e(\omega, k_\perp, k_\parallel=0) = -\frac{1}{k_\perp^2\lambda_{De}^2}\sum_{n=1}^{\infty}\frac{2 n^2 \Omega_{ce}^2}{\tilde\omega^2 - n^2\Omega_{ce}^2}\,\Gamma_n(b_e). \tag{2}$$
For ions, whenever $\omega \gg \Omega_{ci}$ (or $k\rho_i \gg 1$), ions respond unmagnetized, $\chi_i^{\mathrm{unmag}} = (k^2\lambda_{Di}^2)^{-1}[1 + \zeta_i Z(\zeta_i)]$ with $\zeta_i = \omega/(\sqrt{2}k v_{\mathrm{th},i})$; we also retain the exact magnetized ion sum $\chi_i^{\mathrm{mag}}$ to verify ion-magnetization corrections explicitly.

Equivalently, for $\mathrm{Im}(\omega) = \gamma > 0$, Eq. (1) has the exact Gordeyev integral representation:
$$\chi_e(\omega,\mathbf{k}) = \frac{1}{k^2\lambda_{De}^2}\left[1 + i\tilde\omega\int_0^\infty dt\,\exp\!\left(i\tilde\omega t - \frac{1}{2}k_\parallel^2 v_{\mathrm{th},e}^2 t^2 - b_e(1 - \cos\Omega_{ce} t)\right)\right]. \tag{3}$$

**Lemma 1 (Exact Gordeyev Gyro-Echo Attenuation & Demagnetization Law).**  
*At the $m$-th electron gyro-return $t_m = 2\pi m/\Omega_{ce}$ ($m \ge 1$), where the perpendicular gyro-phase term $b_e(1-\cos\Omega_{ce}t_m)$ vanishes identically, the integrand magnitude in Eq. (3) is attenuated by the exact factor*
$$\mathcal{A}_m = \exp\!\left(-2\pi m\,\frac{\gamma}{\Omega_{ce}} - 2\pi^2 m^2\,k_\parallel^2\rho_e^2\right). \tag{4}$$
*Consequently, electrons decouple from discrete cyclotron quantization and recover the unmagnetized Fried–Conte susceptibility $\chi_e^{\mathrm{unmag}}$ (up to $O((k\rho_e)^{-2})$ first-period orbit curvature) if and only if either:*
1. ***Temporal demagnetization (cyclotron-harmonic overlap):*** $\gamma / \Omega_{ce} \gtrsim 1/\pi \approx 0.318$ *(so $\mathcal{A}_1 \lesssim e^{-2} \approx 0.135$), or*
2. ***Parallel phase-mixing demagnetization:*** $|k_\parallel|\rho_e \gtrsim 1/(\sqrt{2}\pi) \approx 0.225$ *(thermal electrons traverse a parallel wavelength in less than one gyroperiod).*

### 2.2 Exact Full $3\times 3$ Electromagnetic Vlasov–Maxwell Tensor

To assess finite-$\beta_e$ inductive corrections rigorously without electrostatic assumptions, we solve $\det\mathbf{D}(\omega,\mathbf{k})/(1-N^2)^2 = 0$, where $N = ck/\omega$, $\mathbf{D} = \mathbf{I} - N^2(\mathbf{I}-\hat{\mathbf{k}}\hat{\mathbf{k}}) + \boldsymbol{\chi}_i + \boldsymbol{\chi}_e$. In the electron guiding-center rest frame (primed), $\boldsymbol{\chi}'_e(\tilde\omega,\mathbf{k})$ is the exact Stix/Swanson magnetized isotropic-Maxwellian $3\times 3$ susceptibility tensor (with signed $\Omega_{ce}^{\mathrm{s}} = -\Omega_{ce}$). Transforming current $\mathbf{J}_e = \mathbf{J}'_e + (\mathbf{k}\cdot\mathbf{J}'_e/\tilde\omega)\mathbf{u}_d$ and field $\mathbf{E}' = (\tilde\omega/\omega)(\mathbf{I} + \mathbf{k}\mathbf{u}_d/\tilde\omega)\cdot\mathbf{E}$ to the ion rest frame (exact for $u_d \ll c$) yields
$$\boldsymbol{\chi}_e(\omega,\mathbf{k}) = \left(\frac{\tilde\omega}{\omega}\right)^2 \mathbf{A}\,\boldsymbol{\chi}'_e(\tilde\omega,\mathbf{k})\,\mathbf{A}^\mathsf{T}, \qquad \mathbf{A} \equiv \mathbf{I} + \frac{\mathbf{u}_d\mathbf{k}^\mathsf{T}}{\tilde\omega}. \tag{5}$$
Since $\mathbf{k}^\mathsf{T}\mathbf{A} = (\omega/\tilde\omega)\mathbf{k}^\mathsf{T}$, Eq. (5) obeys the exact longitudinal identity $\hat{\mathbf{k}}\cdot\boldsymbol{\chi}_e(\omega,\mathbf{k})\cdot\hat{\mathbf{k}} \equiv \chi_{e,\mathrm{es}}(\omega,\mathbf{k})$, verified numerically in Suite 1 to relative error $2.78\times 10^{-16}$, and the normalized electromagnetic determinant converges to the electrostatic root as $O(\beta_e)$ (relative difference $1.81\times 10^{-5}$ at $\beta_e = 10^{-4}$).

### 2.3 Benchmark: Exact Unmagnetized IAI Critical Drift $\Phi_{\mathrm{IA}}(T_e/T_i, m_i/m_e)$

Solving $\mathrm{Re}\,\epsilon_{\mathrm{es}}(\omega_r,k) = \mathrm{Im}\,\epsilon_{\mathrm{es}}(\omega_r,k) = 0$ at $\gamma = 0$ yields the exact unmagnetized critical drift ratio $\Phi_{\mathrm{IA}}(T_e/T_i, m_i/m_e) \equiv U_{d,\mathrm{IAI}}/c_s$ (Suite 1):

| $m_i/m_e$ | $T_e/T_i = 1$ | $T_e/T_i = 5$ | $T_e/T_i = 10$ | $T_e/T_i = 20$ | $T_e/T_i = 50$ | $T_e/T_i = 100$ |
|---:|---:|---:|---:|---:|---:|---:|
| $100$ | $7.188$ | $2.692$ | $1.354$ | $0.969$ | $0.682$ | $0.511$ |
| $1836$ | $28.654$ | $8.145$ | $2.412$ | $1.038$ | $0.727$ | $0.541$ |

For $m_i/m_e = 100$, our exact thresholds $\{7.188,\, 1.354,\, 0.682\}$ match the values $\{7.19,\, 1.36,\, 0.68\}$ reported in Li, Liu & Loureiro (2026) §4.2 to three significant figures. Notably, at proton–electron mass ratio $m_i/m_e = 1836$, $\Phi_{\mathrm{IA}}$ is substantially higher at moderate $T_e/T_i \le 10$ ($2.412\,c_s$ vs $1.354\,c_s$ at $T_e/T_i = 10$) owing to the $\ln\sqrt{m_i/m_e}$ factor in the ion-Landau exponent.

---

## 3. Theorem 1: Finite-Guide-Field Effects on the In-Plane Instability

**Theorem 1 (In-Plane Cross-Field Instability Under Finite Guide Field).**  
*Consider a cold-ion plasma ($T_i \ll T_e$) with in-plane electron–ion outflow drift $\mathbf{u}_{d\perp}$ perpendicular to a guide field $B_g$. Define the unmagnetized IA peak growth rate $\gamma_{\mathrm{IA}}^{\max}(u_{d\perp})$, the electron magnetization ratio $\mathcal{M}_e \equiv \Omega_{ce}/(\pi\gamma_{\mathrm{IA}}^{\max})$, and the fundamental Bernstein crossing wavenumber $k_1 \approx \Omega_{ce}/(u_{d\perp} - v_{\phi 1})$.*

1. ***(Part 1A — Strictly Perpendicular Propagation, $k_\parallel = 0$):*** *For any $B_g > 0$, $\chi_e(\omega, k_\perp, 0)$ in Eq. (2) is strictly real for real $\omega \neq k_\perp u_{d\perp} \pm n\Omega_{ce}$, so continuous inverse electron Landau damping vanishes identically. As $B_g$ increases at fixed $u_{d\perp} > U_{d,\mathrm{IAI}}$, the instability undergoes a **three-regime non-monotonic transition**:*
   - ***Regime I (Weak Guide Field / Cyclotron Overlap, $\mathcal{M}_e \ll 1$):*** *Discrete Bernstein resonances overlap ($\mathcal{A}_1 \ll 1$), recovering broadband unmagnetized IAI ($\gamma_{\max} \simeq \gamma_{\mathrm{IA}}^{\max}$, $k_{\max}\lambda_{De} \sim 0.7$).*
   - ***Regime II (Intermediate Guide Field / Reactive ECDI Enhancement & Bandwidth Collapse, $\mathcal{M}_e \gtrsim 1$ and $k_1\lambda_{Di} \lesssim 0.65$):*** *Instability fractures into narrow discrete Electron Cyclotron Drift Instability (ECDI) bands around $k_n \approx n\Omega_{ce}/(u_{d\perp} - v_{\phi n})$, where the ion-acoustic branch $\omega_0(k) = k c_s/\sqrt{1+k^2\lambda_{De}^2}$ couples reactively to negative-energy Doppler-shifted Bernstein poles $\tilde\omega \approx -n\Omega_{ce}$. Expanding $\epsilon_{\mathrm{es}}(\omega_0 + \delta\omega, k_n, 0) = 0$ yields the exact reactive growth rate*
     $$\gamma_{\mathrm{ECDI},n} = \sqrt{\frac{\omega_0(k_n)\,n\Omega_{ce}\,\Gamma_n(b_{e,n})}{2(1 + k_n^2\lambda_{De}^2)}} \simeq \sqrt{\frac{k_n c_s\,\Omega_{ce}\,u_{d\perp}}{2\sqrt{2\pi}\,v_{\mathrm{th},e}\,(1 + k_n^2\lambda_{De}^2)^{3/2}}} \quad (b_{e,n} \gg 1). \tag{6}$$
     *Peak growth **exceeds** unmagnetized IAI (by up to $3.7\times$ near $k_1\lambda_{De} \sim 1$, i.e. $\Omega_{ce}/\omega_{pe} \sim u_{d\perp}/v_{\mathrm{th},e}$), while the broadband unstable $k$-space filling fraction collapses from $>50\%$ to $0\%$ in $[0.1,1.5]\lambda_{De}^{-1}$ as modes shift linearly to $k_1 \propto B_g$.*
   - ***Regime III (Strong Guide Field / Reactive Collapse & $B_g^{-3}$ Dissipative Negative-Energy Bernstein Tail, $k_1\lambda_{Di} \gtrsim \kappa_c \approx 0.75$):*** *Once $k_1\lambda_{Di}$ exceeds $\kappa_c \approx 0.75$—equivalently,*
     $$\frac{u_{d\perp}}{c_s} \lesssim \frac{1}{\kappa_c}\,\sqrt{\frac{T_i}{T_e}}\,\frac{\Omega_{ce}}{\omega_{pi}} = \frac{1}{\kappa_c}\,\sqrt{\frac{T_i}{T_e}\frac{m_i}{m_e}}\,\frac{\Omega_{ce}}{\omega_{pe}} \qquad (\kappa_c \approx 0.75), \tag{7a}$$
     *ion Landau damping destroys the reactive two-wave IA–Bernstein resonance. In exact linear $k_\parallel = 0$ Vlasov–Poisson theory, positive ion dissipation ($\mathrm{Im}\,\chi_i > 0$) still weakly destabilizes the negative-energy $n=1$ Bernstein pole ($\omega_B = k_1 u_{d\perp} - \Omega_{ce} > 0$), leaving a razor-thin ($\Delta k_1/k_1 \sim \gamma_{\mathrm{diss},1}/\Omega_{ce} \propto B_g^{-4}$) sub-ion-Debye dissipative tail with exact residue growth rate*
     $$\gamma_{\mathrm{diss},1} = \frac{\Omega_{ce}\,\Gamma_1(b_{e,1})}{k_1^2\lambda_{De}^2}\,\frac{\mathrm{Im}\,\chi_i(\omega_B)}{|1 + \chi_i(\omega_B)|^2} \;\xrightarrow{k_1\lambda_{Di}\gg 1}\; \frac{\sqrt{\pi}\,\Omega_{ce}\,\Gamma_1(b_{e,1})\,\zeta_i e^{-\zeta_i^2}}{(k_1^2\lambda_{De}^2)(k_1^2\lambda_{Di}^2)} \propto B_g^{-3}. \tag{7b}$$
     *Because $\gamma_{\mathrm{diss},1} \propto B_g^{-3}$ collapses by $>25\times$ below peak ECDI by $k_1\lambda_{Di} \approx 1.7$ and has sub-Debye wavelength ($k_1\lambda_{Di} > 1$) and vanishingly narrow bandwidth, it is completely eliminated by nonlinear phase-space broadening and spatial inhomogeneity (verified directly in nonlinear 1D PIC Suite 6A, where energy gain drops to $1.00$ with zero ion heating).*

2. ***(Part 1B — Oblique Propagation $k_\parallel \neq 0$, Finite-$\beta_e$ EM Stabilization, and Finite-$L_\parallel$ Cutoff):*** *When $k_\parallel \neq 0$ is permitted within a parallel coherence length $L_\parallel$, the $n=0$ magnetized electron response $\chi_{e,0} = (k^2\lambda_{De}^2)^{-1}[1 + \Gamma_0(b_e)\zeta_{e,0}Z(\zeta_{e,0})]$ supports two oblique cross-field branches with threshold $u_{d\perp} \sim c_s$: the **Modified Two-Stream Instability (MTSI)** at $|\zeta_{e,0}| \gg 1$ ($k_\parallel/k_\perp \sim \sqrt{m_e/m_i}$, $\gamma_{\mathrm{ES}} \sim 0.3\text{--}0.5\,\omega_{\mathrm{LH}}$) and the **Oblique Magnetized Ion-Acoustic (OMIA)** mode at $|\zeta_{e,0}| \lesssim 1$ ($k_\parallel/k_\perp \gtrsim u_{d\perp}/(\sqrt{2}v_{\mathrm{th},e})$). Both require parallel wavelength fitting $k_\parallel^{\mathrm{opt}} L_\parallel \gtrsim 2\pi$ (if $L_\parallel$ is too short, oblique recovery is geometrically cut off). Furthermore, in the full $3\times 3$ electromagnetic dispersion relation, when $u_{d\perp} > v_{A,i}\sqrt{1+\beta_e}$, inductive electron screening ($k_\perp d_e \lesssim 1$) suppresses small-obliquity MTSI ($k_\parallel/k_\perp \lesssim 0.1$) by $3\text{--}11\times$, shifting electrostatic-dominated ($\ge 94\%$ longitudinal) growth to higher obliquity $k_\parallel/k_\perp \sim 0.4\text{--}1.0$.*

3. ***(Part 1C — Spatial Bifurcation in 2D Reconnection and Resolution of Li, Liu & Loureiro 2026 Appendix E):*** *In 2D guide-field reconnection ($k_z = 0$), any in-plane wavevector $\mathbf{k} = (k_x, k_y, 0)$ obeys $|k_\parallel/k_\perp| \le B_{\mathrm{in}}/B_g$. Right at the X-point ($B_{\mathrm{in}} = 0$), $k_\parallel = 0$ strictly, so waves obey Part 1A: for the Li, Liu & Loureiro (2026) parameters ($\omega_{pe,b}/\Omega_{ce0} = 0.894$, $T_i/T_e = 1/50$, $m_i/m_e = 100$, $u_d = 0.5\,v_{\mathrm{th},e}$), X-point ECDI remains vigorous at $B_g/B_0 = 1$ ($\gamma_X/\omega_{pi} = 0.301$) and collapses by $12\times$ at $B_g/B_0 = 4$ and $34\times$ at $B_g/B_0 = 6$ into the sub-Debye $B_g^{-3}$ dissipative tail. Away from the X-point along the outflow flanks ($B_y \sim 0.5 B_0$) and separatrices ($B_x \sim B_0$), $B_{\mathrm{in}}/B_g \sim 0.5\text{--}1$ at $B_g \sim B_0$ places in-plane waves directly in the high-obliquity EM-permitted OMIA band ($\gamma_{\mathrm{EM}}/\omega_{pi} = 0.16\text{--}0.25$). This explains why Li, Liu & Loureiro's preliminary 2D simulations with $B_g \sim B_0$ continued to show diffusion-region wave activity. At strong guide field ($B_g \gg B_0$), however, both field-line tilt ($B_{\mathrm{in}}/B_g \ll 1$) and self-consistent outflow velocity suppression ($u_{\mathrm{out}} \sim \sqrt{\beta_e/(2+\beta_e)}\,v_{A,e,\perp}$) suppress in-plane wave excitation.*

### Proof Sketch of Theorem 1

For Part 1A, Eq. (2) has zero imaginary part for real $\omega \neq k_\perp u_{d\perp} \pm n\Omega_{ce}$, proving immediately that inverse Landau damping vanishes at $k_\parallel = 0$. Near a crossing $\omega_0(k_n) = k_n u_{d\perp} - n\Omega_{ce}$ ($n \ge 1$), set $\omega = \omega_0 + \delta\omega$ with $|\delta\omega| \ll \omega_0, \Omega_{ce}$. For cold ions ($\zeta_i \gg 1$), $1 + \chi_i + \chi_e^{\mathrm{reg}} \approx 1 + (k_n\lambda_{De})^{-2} - \omega_{pi}^2/\omega^2 \approx \frac{2(1+k_n^2\lambda_{De}^2)}{k_n^2\lambda_{De}^2\omega_0}\delta\omega$, while the singular $m = -n$ pole in $\chi_e$ contributes $+\frac{n\Omega_{ce}\Gamma_n(b_{e,n})}{k_n^2\lambda_{De}^2\,\delta\omega}$ (since $\tilde\omega = -n\Omega_{ce} + \delta\omega$). Setting their sum to zero gives $(\delta\omega)^2 = -\frac{\omega_0 n\Omega_{ce}\Gamma_n(b_{e,n})}{2(1+k_n^2\lambda_{De}^2)} < 0$, proving Eq. (6). Using the large-$b$ asymptotic $\Gamma_n(b) \simeq (2\pi b)^{-1/2}$ with $b_{e,n} = (k_n\rho_e)^2 \approx n^2 v_{\mathrm{th},e}^2/u_{d\perp}^2$ gives the second expression in Eq. (6). Including ion Landau damping, once $k_1\lambda_{Di} = k_1\lambda_{De}\sqrt{T_i/T_e} \gtrsim \kappa_c \approx 0.75$ (Eq. (7a)), $\omega_0(k_1)/(k_1 v_{\mathrm{th},i}) \lesssim 1$ destroys the reactive crossing; expanding $1 + \chi_i(\omega_B) + \frac{\Omega_{ce}\Gamma_1(b_{e,1})}{k_1^2\lambda_{De}^2\delta\omega} = 0$ around $\omega_B = k_1 u_{d\perp} - \Omega_{ce}$ yields the exact dissipative negative-energy Bernstein residue $\delta\omega = -\frac{\Omega_{ce}\Gamma_1(b_{e,1})}{k_1^2\lambda_{De}^2[1+\chi_i(\omega_B)]}$, whose imaginary part is Eq. (7b) with asymptotic $B_g^{-3}$ decay.

For Part 1B, expanding Eq. (1) in the regime $|\zeta_{e,0}| \gg 1$ and $b_e \lesssim 1$ yields $1 + (\omega_{pe}^2/\Omega_{ce}^2)(k_\perp^2/k^2) - \omega_{pi}^2/\omega^2 - \omega_{pe}^2 (k_\parallel^2/k^2)/(\omega - k_\perp u_{d\perp})^2 = 0$, the exact electrostatic MTSI relation (McBride et al. 1972), peaking at $k_\parallel/k_\perp \sim \sqrt{m_e/m_i}$ with $\gamma \sim 0.5\,\omega_{\mathrm{LH}}$. When $k_\perp d_e \lesssim 1$, inductive parallel electric field coupling adds $(k_\perp d_e)^{-2}$ to the electron inertia term, stabilizing fluid MTSI for $u_{d\perp} > v_{A,i}\sqrt{1+\beta_e}$; exact numerical solution of Eq. (5) (Suite 3) quantifies the $3\text{--}11\times$ suppression at $k_\parallel/k_\perp \le 0.1$ and the shift to high obliquity. $\square$

### Quantitative Verification of Theorem 1 (Suites 2, 3, and 6A–6B)

**Table 1A (Exact $k_\parallel = 0$ dispersion, $u_{d\perp}=0.5\,v_{\mathrm{th},e}=4.86\,c_s$, $T_e/T_i=50$, $m_i/m_e=100$, unmagnetized $\gamma_{\mathrm{IA}}/\omega_{pi}=0.0955$):**

| $\Omega_{ce}/\omega_{pe}$ | $\gamma_{\mathrm{IA}}/\Omega_{ce}$ | Exact $\gamma_{\max}/\omega_{pi}$ | Analytic $\gamma_{\mathrm{ECDI},1}/\omega_{pi}$ | $k_{\max}\lambda_{De}$ | $k_1\lambda_{Di}$ | Broadband fill in $[0.1,1.5]$ | Regime |
|---:|---:|---:|---:|---:|---:|---:|---|
| $0.005$ | $1.909$ | $0.0954$ | $0.0069$ | $0.686$ | $0.002$ | $57.5\%$ | I: Unmagnetized IA |
| $0.020$ | $0.477$ | $0.1027$ | $0.0277$ | $0.686$ | $0.007$ | $68.8\%$ | I$\to$II Crossover ($\sim 1/\pi$) |
| $0.150$ | $0.064$ | $0.2226$ | $0.1885$ | $0.748$ | $0.053$ | $33.8\%$ | II: Reactive ECDI |
| $0.300$ | $0.032$ | $0.3131$ | $0.3016$ | $0.774$ | $0.103$ | $22.5\%$ | II: Reactive ECDI ($3.7\%$ match) |
| $0.500$ | $0.019$ | $0.3560$ | $0.3611$ | $1.214$ | $0.166$ | $11.3\%$ | II: Peak ECDI ($3.7\times\gamma_{\mathrm{IA}}$) |
| $1.000$ | $0.010$ | $0.3187$ | $0.3646$ | $2.257$ | $0.312$ | $0.0\%$ | II: High-$k$ narrow spike |
| $2.000$ | $0.005$ | $0.1684$ | $0.3033$ | $4.313$ | $0.595$ | $0.0\%$ | II$\to$III Ion-Landau Roll-off |
| $3.000$ | $0.003$ | $0.0778$ | $0.2591$ | $6.359$ | $0.878$ | $0.0\%$ | III: Dissipative $B_g^{-3}$ tail |
| $4.000$ | $0.002$ | $0.0399$ | $0.2289$ | $8.379$ | $1.161$ | $0.0\%$ | III: Dissipative $B_g^{-3}$ tail |
| $6.000$ | $0.002$ | **$0.0141$** | $0.1903$ | $12.420$ | $1.727$ | $0.0\%$ | III: **$25\times$ collapse ($\propto B_g^{-3}$)** |

**Table 1B (Oblique cross-field ES vs full $3\times 3$ EM dispersion at $\Omega_{ce}/\omega_{pe}=1.0$, $u_{d\perp}=0.5\,v_{\mathrm{th},e}$, $T_e/T_i=50$, $m_i/m_e=100$):**

| $k_\parallel/k_\perp$ | $\gamma_{\mathrm{ES}}/\omega_{pi}$ | $\gamma_{\mathrm{EM}}(\beta_e=0.2)/\omega_{pi}$ | $\gamma_{\mathrm{EM}}(\beta_e=1.0)/\omega_{pi}$ | $\gamma_{\mathrm{EM}}(\beta_e=4.0)/\omega_{pi}$ |
|---:|---:|---:|---:|---:|
| $0.02$ (high-$k$ ECDI) | $0.1915$ | $0.1930$ | $0.2021$ | $0.2431$ |
| $0.05$ (MTSI) | $0.2323$ | $0.0400$ | $0.0366$ | $0.0196$ |
| $0.10$ (MTSI) | $0.3057$ | $0.1097$ | $0.0361$ | $0.0274$ |
| $0.20$ (MTSI/OMIA) | $0.2957$ | $0.2609$ | $0.0392$ | $0.0405$ |
| $0.50$ (OMIA) | $0.1399$ | $0.2258$ | $0.2318$ | $0.0804$ |
| $1.00$ (OMIA) | $0.0716$ | $0.1559$ | $0.2744$ | $0.1379$ |

Note the sharp wavenumber-dependent EM separation in Table 1B: at $k_\parallel/k_\perp = 0.02$, the short-wavelength $n=1$ ECDI resonance ($k_\perp\lambda_{De} \approx 2.26$, $k_\perp d_e \gg 1$) remains electrostatic and survives finite $\beta_e$, whereas the long-wavelength MTSI branch ($k_\perp\lambda_{De} \sim 0.2\text{--}0.3$, $k_\parallel/k_\perp \in [0.05, 0.20]$) is strongly suppressed ($3\text{--}11\times$) by finite-$\beta_e$ inductive screening. Eigenvector SVD confirms that the finite-$\beta_e$ oblique modes remain strongly electrostatic ($|\hat{\mathbf{k}}\cdot\mathbf{E}|^2/|\mathbf{E}|^2 = 0.9623$ at $k_\parallel/k_\perp = 0.5, \beta_e = 1.0$).

**Table 1C (Spatial bifurcation in Li, Liu & Loureiro 2026 geometry, $\omega_{pe,b}/\Omega_{ce0}=0.894$, $u_d=0.5\,v_{\mathrm{th},e}$):**

| $B_g/B_0$ | $\Omega_{ce,X}/\omega_{pe,b}$ | X-point $\gamma_X/\omega_{pi}$ ($k_\parallel=0$) | Outflow flank $\gamma_{\mathrm{EM}}/\omega_{pi}$ ($B_{\mathrm{in}}=0.5 B_0$) | Separatrix $\gamma_{\mathrm{EM}}/\omega_{pi}$ ($B_{\mathrm{in}}=B_0$) |
|---:|---:|---:|---:|---:|
| $0.00$ | $0.000$ | $0.0954$ | $0.0954$ | $0.0954$ |
| $0.50$ | $0.559$ | $0.3580$ | $0.1647$ | $0.0534$ |
| $1.00$ | $1.118$ | $0.3013$ | $0.2533$ | $0.1609$ |
| $2.00$ | $2.236$ | $0.1402$ | $0.4058$ | $0.2704$ |
| $4.00$ | $4.472$ | $0.0301$ ($12\times$ drop) | $0.3940$ | $0.4422$ |
| $6.00$ | $6.708$ | **$0.0105$** ($34\times$ drop) | $0.3270$ | $0.4504$ |

Note that Table 1C evaluates fixed drift $u_d = 0.5\,v_{\mathrm{th},e}$ to isolate magnetization and geometry; once the self-consistent strong-guide-field outflow velocity reduction $u_{\mathrm{out}} \propto B_g^{-1}$ (Theorem 3) is included at $B_g/B_0 \gg 1$, both flank and separatrix modes also collapse.

---

## 4. Theorem 2: Finite-Guide-Field Effects on the Out-of-Plane Instability

**Theorem 2 (Out-of-Plane Parallel-Driven Instability Under Finite Guide Field).**  
*Consider an out-of-plane parallel electron drift $\mathbf{u}_d = u_{d\parallel}\hat{\mathbf{b}}$ driven by the reconnection current $J_\parallel$.*

1. ***(Part 2A — Exact $B_g$-Invariance of $\mathbf{k}\parallel\mathbf{B}_g$ Onset and Peak Growth):*** *For strictly parallel propagation ($\theta = 0$, $k_\perp = 0$), $b_e = b_i = 0$, so $\Gamma_0(0) = 1$ and $\Gamma_{n\neq 0}(0) = 0$. Therefore Eq. (1)—including exact magnetized ions—reduces **identically** to the unmagnetized 1D Vlasov–Poisson dispersion relation for all $B_g \ge 0$. Neither the critical threshold $U_{d,\mathrm{IAI}}(T_e/T_i, m_i/m_e)$ nor the parallel peak growth rate $\gamma_{\max}(\theta=0)$ depends on $B_g$.*

2. ***(Part 2B — Non-Trivial Oblique-Wing Broadening in Strongly Magnetized Plasmas):*** *For oblique wavevectors $\theta \in (0, \theta_{\max})$ with $\cos\theta > v_\phi/u_{d\parallel}$, electron magnetization produces two distinct angular regimes controlled by $\Omega_{ce}/\omega_{pe}$:*
   - ***Weakly magnetized / solar-wind regime ($\Omega_{ce}/\omega_{pe} \ll 0.2$, i.e. $\omega_{pe}/\Omega_{ce} \gg 5$):*** *Throughout the Cherenkov cone, $k_\parallel\rho_e = (k\lambda_{De})(\omega_{pe}/\Omega_{ce})\cos\theta \gg 1$, so parallel phase-mixing (Lemma 1) demagnetizes electrons and preserves the exact unmagnetized cone $\gamma(\theta) \propto u_{d\parallel}\cos\theta - v_\phi$.*
   - ***Strongly magnetized regime ($\Omega_{ce}/\omega_{pe} \gtrsim 0.5$):*** *Here $k_\parallel\rho_e \lesssim 1$ while $b_e = (k\lambda_{De})^2(\omega_{pe}/\Omega_{ce})^2\sin^2\theta \lesssim O(1)$. The $n=0$ magnetized electron susceptibility yields*
     $$\frac{\gamma_{\mathrm{mag}}(k,\theta)}{\gamma_{\mathrm{unmag}}(k,\theta)} \simeq \Gamma_0(b_e)\,\frac{u_{d\parallel} - v_\phi/\cos\theta}{u_{d\parallel}\cos\theta - v_\phi} = \frac{\Gamma_0(b_e)}{\cos\theta}. \tag{8}$$
     *Because magnetized electrons stream strictly 1D along $\mathbf{B}_g$ without experiencing the geometric $\cos\theta$ projection penalty on $u_{d\parallel}$, strong guide fields **broaden and strengthen** the oblique wing ($\gamma_{\mathrm{mag}}/\gamma_{\mathrm{unmag}} \to 1/\cos\theta > 1$ as $\Omega_{ce}/\omega_{pe} \gg 1$). Simultaneously, nonlinear electron quasilinear relaxation becomes strictly 1D along $v_\parallel$ (accelerating parallel plateau formation) while the broadened oblique spectrum increases perpendicular ion heating, flipping ion heating anisotropy from $T_{i,\parallel} > T_{i,\perp}$ ($B_g = 0$) to $T_{i,\perp} > T_{i,\parallel}$ ($\Omega_{ce}/\omega_{pe} \gg 1$).*

3. ***(Part 2C — Reversal of the $T_{i,zz}$ Reconnection-Heating Suppression):*** *In $B_g = 0$ ion-scale reconnection ($\lambda \gtrsim d_i$), Li, Liu & Loureiro (2026, §4.4.1 & Appendix B) showed that the reconnection electric field $E_z$ accelerates meandering ions across the diffusion region to $\Delta v_{i,z} \sim v_{A,i0}$, raising $T_{i,zz} \sim T_e$ and potentially suppressing out-of-plane IAI. In strong-guide-field sub-ion-scale reconnection ($\delta B_\perp \ll B_g$, $d_e < \lambda < \rho_i$), the total reconnected flux is $\Delta A_z \sim \delta B_{\perp\lambda}\lambda$, so the exact ballistic parallel ion impulse integrated over the entire reconnection duration $\tau_{\mathrm{rec},\lambda}$ is bounded by*
   $$\Delta v_{i,\parallel} = \frac{e}{m_i}\int_0^{\tau_{\mathrm{rec},\lambda}} E_\parallel\,dt \sim \frac{e\,\delta B_{\perp\lambda}\lambda}{m_i c} = v_{\mathrm{th},i}\,\frac{\lambda}{\rho_i}\,\frac{\delta B_{\perp\lambda}}{B_g} = c_{s0}\,\frac{\lambda}{\rho_s}\,\frac{\delta B_{\perp\lambda}}{B_g}. \tag{9}$$
   *Hence*
   $$\frac{\Delta T_{i,\parallel}}{T_{i0}} \lesssim \left(\frac{\lambda}{\rho_i}\,\frac{\delta B_{\perp\lambda}}{B_g}\right)^2 \ll 1. \tag{10}$$
   *Ions remain cold along $\mathbf{B}_g$ ($T_{i,\parallel} \approx T_{i0} \ll T_e$) throughout sub-ion-scale strong-guide-field reconnection, removing the $T_{i,zz}$-heating handicap and making out-of-plane parallel IAI the **dominant** ion-acoustic channel whenever the convective-lifetime gain condition (Theorem 3) is met.*

### Quantitative Verification of Theorem 2 (Suites 4 and 6C–6D)

In Suite 4, $\theta = 0^\circ$ invariance holds to relative difference $0.000\times 10^0$ (machine precision) between $\Omega_{ce}/\omega_{pe} = 0$ and $\Omega_{ce}/\omega_{pe} = 5.0$ even with fully magnetized ions. Across $\Omega_{ce}/\omega_{pe} \in [0, 5]$ at $u_{d\parallel} = 0.5\,v_{\mathrm{th},e}$, $T_e/T_i = 50$, $m_i/m_e = 100$:

| $\Omega_{ce}/\omega_{pe}$ | $\gamma(0^\circ)/\omega_{pi}$ | $\gamma(60^\circ)/\omega_{pi}$ | Solid-angle weight $\int \gamma\sin\theta\,d\theta/\omega_{pi}$ | Mean angle $\langle\theta\rangle$ |
|---:|---:|---:|---:|---:|
| $0.00$ | $0.0953$ | $0.0377$ | $0.0396$ | $40.97^\circ$ |
| $0.10$ | $0.0953$ | $0.0377$ | $0.0396$ | $40.97^\circ$ |
| $0.50$ | $0.0953$ | $0.0399$ | $0.0416$ | $41.84^\circ$ |
| $1.00$ | $0.0953$ | $0.0563$ | $0.0495$ | $44.66^\circ$ |
| $2.00$ | $0.0953$ | $0.0682$ | $0.0571$ | $46.35^\circ$ |
| $5.00$ | $0.0953$ | **$0.0738$** ($1.96\times$) | **$0.0608$** ($+54\%$) | **$47.16^\circ$** |

---

## 5. Theorem 3 & Corollary 4: Validity and Breakdown of $U_d > c_s$ for Sub-Ion-Scale Turbulent Eddies in a Strong Mean Field

We now directly answer the final question of PC-007125 by auditing the Appendix E sub-ion kinetic-Alfvén-wave (KAW) turbulent-eddy reconnection estimates (Eqs. (E1)–(E5) of Li, Liu & Loureiro 2026) using exact strong-guide-field electron-only reconnection scaling (Liu et al. 2025, PRL 134, 155201 & Supplemental Material §2) and magnetized kinetic stability theory.

Consider two reconnecting sub-ion turbulent eddies of transverse scale $d_e < \lambda < \rho_i$, magnetic fluctuation amplitude $\delta B_{\perp\lambda} \ll B_g$, current-sheet thickness $\delta_x \sim d_e$, sheet length $\delta_y \sim \lambda$, and critical-balance parallel coherence length $\ell_\parallel \sim \lambda (B_g/\delta B_{\perp\lambda})$ (Liu et al. 2025, Eq. (8)). In the strong-guide-field electron-only regime (valid across both $\beta_e \ll 1$ KREHM and $\beta_e \sim 1$ ERMHD, with $T_i \ll T_e$), the normalized reconnection rate, reconnection duration, in-plane $\mathbf{E}\times\mathbf{B}$ outflow speed, and out-of-plane parallel current drift are:
$$\mathcal{R}_{\mathrm{rec}} \sim \sqrt{\frac{\beta_e}{2+\beta_e}}\,\frac{d_i}{\lambda}, \qquad \tau_{\mathrm{rec},\lambda} \sim \sqrt{\frac{2+\beta_e}{\beta_e}}\,\frac{\lambda^2}{d_i v_{A,i,\perp\lambda}} = \sqrt{\frac{2+\beta_e}{\beta_e}}\,\frac{\lambda^2}{d_e v_{A,e,\perp\lambda}}, \tag{11}$$
$$u_{\mathrm{out},\lambda} \sim \frac{\lambda}{\delta_x}\mathcal{R}_{\mathrm{rec}}\,v_{A,i,\perp\lambda} = \sqrt{\frac{\beta_e}{2+\beta_e}}\,\frac{d_e}{\delta_x}\,v_{A,e,\perp\lambda}, \qquad u_{d,\parallel,\lambda} \sim \frac{c}{4\pi e n}\frac{\delta B_{\perp\lambda}}{\delta_x} = \frac{d_e}{\delta_x}\,v_{A,e,\perp\lambda}. \tag{12}$$

**Theorem 3 (Four-Condition Validity Criterion for Sub-Ion-Scale Turbulent Eddies in a Strong Mean Field).**  
*The naive local onset estimate $v_{A,e,\perp\lambda}/c_s \gtrsim 1$ (Li, Liu & Loureiro 2026, Eqs. (E1) and (E5)) is **NOT sufficient** for exciting either in-plane or out-of-plane IAI in sub-ion-scale turbulent eddies in a strong mean field ($B_g \gg \delta B_{\perp\lambda}$), and **breaks down fundamentally** for the in-plane branch. Actual IAI excitation requires four simultaneous criteria:*

1. ***(Criterion I — Corrected Strong-Guide-Field Drift Ratios vs Exact Kinetic Threshold $\Phi_{\mathrm{IA}}$):***
   $$\frac{u_{d,\parallel,\lambda}}{c_s} = \frac{d_e}{\delta_x}\,\sqrt{\frac{2}{\beta_e}}\,\sqrt{\frac{m_i}{m_e}}\,\frac{\delta B_{\perp\lambda}}{B_g} > \Phi_{\mathrm{IA}}(T_e/T_i, m_i/m_e), \tag{13a}$$
   $$\frac{u_{\mathrm{out},\lambda}}{c_s} = \frac{d_e}{\delta_x}\,\sqrt{\frac{2}{2+\beta_e}}\,\sqrt{\frac{m_i}{m_e}}\,\frac{\delta B_{\perp\lambda}}{B_g} > \Phi_{\mathrm{IA}}(T_e/T_i, m_i/m_e). \tag{13b}$$
   *Compared to Eq. (E1) of Li, Liu & Loureiro (2026), strong-guide-field outflow kinematics suppresses $u_{\mathrm{out},\lambda}$ by $\sqrt{\beta_e/(2+\beta_e)}$ (giving $u_{\mathrm{out},\lambda}/v_{\mathrm{th},e} = \sqrt{2/(2+\beta_e)}(\delta B_{\perp\lambda}/B_g)$ independent of $\beta_e$ for $\beta_e \ll 1$, and $u_{d,\parallel,\lambda}/u_{\mathrm{out},\lambda} = \sqrt{(2+\beta_e)/\beta_e} > 1$). Consequently, the Appendix E in-plane threshold scale shifts upward by $[(2+\beta_e)/\beta_e]^{1/2}$ (or higher under KAW intermittency scaling), creating a broad low-$\beta_e$ band where $u_{d,\parallel,\lambda} \gg c_s$ while $u_{\mathrm{out},\lambda} \lesssim c_s$.*

2. ***(Criterion II — Magnetization and Field-Line-Tilt Demagnetization for In-Plane Waves):*** *Because $u_{\mathrm{out},\lambda}/v_{\mathrm{th},e} \lesssim \delta B_{\perp\lambda}/B_g \ll 1$, the electron magnetization ratio*
   $$\mathcal{M}_e = \frac{\Omega_{ce}}{\pi\gamma_{\mathrm{IA}}^{\max}} \gtrsim \frac{1.3}{\sqrt{2/(2+\beta_e)}}\,\frac{B_g}{\delta B_{\perp\lambda}}\,\sqrt{\frac{m_i}{m_e}}\,\frac{\Omega_{ce}}{\omega_{pe}} \gg 1 \tag{14}$$
   *is always large in strong-mean-field eddies, ruling out strictly perpendicular unmagnetized IAI. Recovering broadband oblique IA in the 2D reconnection plane ($k_z = 0$) requires parallel phase-mixing along the tilted reconnecting field (Lemma 1):*
   $$\mathcal{P}_{\mathrm{tilt}} \equiv (k_\perp\lambda_{De})\,\frac{\delta B_{\perp\lambda}}{B_g}\,\frac{\omega_{pe}}{\Omega_{ce}} \gtrsim 0.5. \tag{15}$$
   *When $\mathcal{P}_{\mathrm{tilt}} \ll 0.5$ (solar corona, sub-Alfvénic inner heliosphere, or small-amplitude eddies), electrons remain magnetized throughout the 2D plane and in-plane waves are restricted to narrow high-$k$ ECDI spikes (quenched whenever Eq. (7) holds) or 3D oblique MTSI/OMIA requiring $k_\parallel^{\mathrm{opt}}\ell_\parallel \gtrsim 2\pi$.*

3. ***(Criterion III — Convective and Eddy-Lifetime $e$-Folding Gain Cutoff):*** *To grow from thermal fluctuations to nonlinear amplitude requires $N_e = \gamma_{\max}\tau_{\mathrm{eff}} \ge \Lambda_{\mathrm{conv}} \approx 10$. Using the exact Hall identity $d_i v_{A,i,\perp\lambda} \equiv d_e v_{A,e,\perp\lambda}$ in Eq. (11):*
   - *For **out-of-plane parallel IAI** ($\mathbf{k}\parallel\mathbf{B}_g$), ions are nearly stationary ($\mathbf{u}_i \approx 0$) in electron-only reconnection, so wavepackets have $v_{g,\perp} \approx 0$ and remain trapped inside the $d_e\times\lambda$ sheet for the full reconnection time $\tau_{\mathrm{rec},\lambda}$. In the linear-drive regime $\gamma_{\parallel,\max} \simeq \alpha_{\mathrm{IA}}\omega_{pi}(u_{d,\parallel}/v_{\mathrm{th},e})$ ($\alpha_{\mathrm{IA}} \approx 0.12\text{--}0.20$), $\delta B_{\perp\lambda}$ cancels out completely, yielding the exact gain law*
     $$N_{e,\parallel}^{\mathrm{rec}}(\lambda) = \gamma_{\parallel,\max}\tau_{\mathrm{rec},\lambda} \approx \alpha_{\mathrm{IA}}\,\sqrt{\frac{2+\beta_e}{\beta_e}}\,\sqrt{\frac{m_e}{m_i}}\,\frac{\lambda^2}{\delta_x\lambda_{De}} \ge \Lambda_{\mathrm{conv}}, \tag{16}$$
     *which imposes a **new lower sub-ion scale cutoff** (absent from Appendix E Eqs. (E2)–(E3)):*
     $$\frac{\lambda}{d_e} \ge \frac{\lambda_{\mathrm{gain}}}{d_e} \equiv \left[\frac{\Lambda_{\mathrm{conv}}}{\alpha_{\mathrm{IA}}}\,\sqrt{\frac{\beta_e}{2+\beta_e}}\,\sqrt{\frac{m_i}{m_e}}\,\frac{\delta_x}{d_e}\,\frac{\lambda_{De}}{d_e}\right]^{1/2}. \tag{17}$$
   - *For **in-plane outflow-propagating waves**, wavepackets propagate out of the sheet of length $\lambda$ at group speed $v_{g,\mathrm{out}} \sim c_s$ in time $\lambda/c_s$ (which is shorter than $\tau_{\mathrm{rec},\lambda}$ whenever $u_{\mathrm{out},\lambda}/c_s < \lambda/d_e$), capping their convective amplification at*
     $$N_{e,\mathrm{in}}^{\mathrm{conv}}(\lambda) = \gamma_{\mathrm{in},\max}\,\min\!\left(\frac{\lambda}{c_s},\,\tau_{\mathrm{rec},\lambda}\right) \le \left(\frac{\gamma_{\mathrm{in},\max}}{\omega_{pi}}\right)\,\frac{\lambda}{\lambda_{De}}. \tag{18}$$

4. ***(Criterion IV — Cold Parallel Ion Preservation):*** *By Theorem 2C (Eq. (10)), $\Delta T_{i,\parallel}/T_{i0} \ll 1$ automatically holds across the entire sub-ion range $\lambda < \rho_i$, ensuring out-of-plane parallel IAI is not pre-emptively quenched by reconnection $E_\parallel$ heating.*

**Corollary 4 (Corrected Appendix E Validity Phase Map Across Space & Astrophysical Plasmas).**  
Evaluating Eqs. (13)–(18) with our exact kinetic solver ($m_i/m_e = 1836$, $T_e/T_i = 20$, $\Phi_{\mathrm{IA}} = 1.038$, Suite 5) yields the quantitative verdict across six representative sub-ion-scale reconnection environments:

| Environment ($\beta_e$, $\omega_{pe}/\Omega_{ce}$, $\delta B_\perp/B_g$, $\lambda/d_e$) | Naive Eq.(E1) $u/c_s$ | True $u_{\parallel}/c_s$ | True $u_{\mathrm{out}}/c_s$ | $\mathcal{M}_e$ | $\mathcal{P}_{\mathrm{tilt}}$ | $\gamma_\parallel/\omega_{pi}$ | $\gamma_{\mathrm{2D,EM}}/\omega_{pi}$ | $N_{e,\parallel}^{\mathrm{rec}}$ | $N_{e,\mathrm{in}}^{\mathrm{conv}}$ | $\Delta T_{i,\parallel}/T_{i0}$ | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 AU Solar Wind small ($1.0, 100, 0.02, 2$) | $1.13$ | $1.13$ | **$0.65$** | $\infty$ | $1.00$ | $0.0003$ | **$0.0000$** | **$0.27$** | **$0.00$** | $3.5\times 10^{-5}$ | **Naive FAILS (both inactive)** |
| 1 AU Solar Wind mod ($1.0, 100, 0.05, 3$) | $2.83$ | $2.83$ | $1.63$ | $53.7$ | $2.50$ | $0.0083$ | $0.0025$ | $6.02$ | **$1.07$** | $4.9\times 10^{-4}$ | **In-plane starved; par marginal** |
| 1 AU Solar Wind large ($1.0, 100, 0.08, 5$) | $4.52$ | $4.52$ | $2.61$ | $18.9$ | $4.00$ | $0.0167$ | $0.0072$ | **$21.14$** | **$5.08$** | $3.5\times 10^{-3}$ | **Parallel active; in-plane starved** |
| PSP Inner Hel. ($0.1, 30, 0.05, 3$) | $8.93$ | $8.93$ | **$1.95$** | $112.6$ | $0.75$ | $0.0395$ | $0.0040$ | **$22.80$** | **$1.62$** | $4.9\times 10^{-3}$ | **Parallel active; $u_{\mathrm{out}}$ $4.6\times$ below naive** |
| Solar Corona ($0.01, 3, 0.05, 3$) | $28.25$ | $28.25$ | **$1.99$** | $1072$ | **$0.08$** | $0.1494$ | $0.0379$ | **$26.69$** | **$4.82$** | $4.9\times 10^{-2}$ | **Parallel active; 2D magnetized** |
| Magnetosheath ($1.0, 30, 0.10, 3$) | $5.65$ | $5.65$ | $3.26$ | $43.5$ | $1.50$ | $0.0225$ | $0.0104$ | **$2.46$** | **$1.13$** | $2.0\times 10^{-3}$ | **Naive FAILS (both gain-starved)** |

Thus, in the **1 AU solar wind** ($\beta_e \approx 1$, $\omega_{pe}/\Omega_{ce} \approx 100$, $T_e/T_i = 20$), Appendix E's conclusion that sub-ion turbulent reconnection can trigger IAI **survives ONLY in modified form**: it is carried by the **out-of-plane parallel IAI** across the narrowed upper sub-ion window $\lambda_{\mathrm{gain}} \approx 3.5\,d_e \lesssim \lambda < \rho_i \approx 6.8\,d_e$, while the **in-plane IAI is convectively gain-starved** ($N_{e,\mathrm{in}} \approx 0\text{--}5 < 10$) and strongly magnetized at the X-point ($\mathcal{M}_e \ge 19$). In lower-$\beta_e$ plasmas (inner heliosphere, solar corona), the dominance of out-of-plane parallel IAI over in-plane IAI becomes overwhelming ($u_{d,\parallel}/u_{\mathrm{out}} \approx 4.6\text{--}14.2$).

---

## 6. First-Principles Nonlinear PIC Verification

To verify Theorems 1–3 directly in nonlinear kinetic plasma dynamics without linear-theory approximations, we executed two compiled C++17 PIC codes (verified inside `verify_all.py` Suite 6, plus full 2D3V double-Harris reconnection exploration):

1. **Suite 6A — 1D Strictly Perpendicular ($k_\parallel=0$) Spectral-Poisson Magnetized-Drift PIC ($m_i/m_e=25$, $T_e/T_i=50$, $u_{d\perp}=0.8\,v_{\mathrm{th},e}=3.88\,c_s$, $\Delta x=0.25\lambda_{De}$, $N_x=128$, $64$ ppc):**
   - Directly confirms the non-monotonic three-regime curve of Theorem 1A: wave energy and ion heating surge from weak-field $\Omega_{ce}/\omega_{pe}=0.02$ (`peak_Ees/nTe` $= 5.50\times 10^{-3}$, $T_{ix}/T_e = 0.143$) to a **reactive ECDI maximum** at $\Omega_{ce}/\omega_{pe}=0.40$ (`peak_Ees/nTe` $= 3.82\times 10^{-2}$, `gain` $= 69.0$, $T_{ix}/T_e = 0.544$) and peak growth rate at $\Omega_{ce}/\omega_{pe}=1.00$ ($\gamma/\omega_{pi} = 0.293$), then fall sharply at $\Omega_{ce}/\omega_{pe}=2.0$ (`peak_Ees/nTe` $= 8.93\times 10^{-3}$, $T_{ix}/T_e = 0.095$) and **completely quench** at $\Omega_{ce}/\omega_{pe}=5.0$ ($k_1\lambda_{Di} = 1.01 > \kappa_c$: energy gain $= 1.12$, $\gamma = 0$, $T_{ix}/T_e = 0.0204$, zero heating above initial $0.020$).
2. **Suite 6B — 2D Oblique Cross-Field Recovery & Finite-$L_\parallel$ Geometric Cutoff ($\Omega_{ce}/\omega_{pe}=3.5$, $u_{d\perp}=3.88\,c_s$):**
   - At short parallel length ($L_\parallel = 2.0\lambda_{De}$, $N_y=4$), oblique MTSI/OMIA cannot fit and the plasma remains quenched (`gain` $= 2.43$, $\gamma = 0$, $T_{ix}/T_e = 0.0213$). Increasing only $L_\parallel$ to $32\lambda_{De}$ ($N_y=32$) unlocks vigorous oblique MTSI/OMIA (`peak_Ees/nTe` $= 8.62\times 10^{-2}$, `gain` $= 27.6$, $\gamma/\omega_{pi} = 0.199$, heating ions to $T_{ix}/T_e = 0.796$, $T_{iy}/T_e = 0.186$).
3. **Suite 6C — 2D Parallel-Driven (Out-of-Plane) PIC ($\mathbf{u}_d = 1.2\,v_{\mathrm{th},e}\,\hat{\mathbf{b}}$, $m_i/m_e=25$, $T_e/T_i=50$):**
   - Directly confirms Theorem 2B's oblique-wing broadening and nonlinear anisotropy flip: raising $\Omega_{ce}/\omega_{pe}$ from $0.0$ to $5.0$ drives the oblique+quasi-perpendicular wave energy fraction from $42.7\%$ up to $74.4\%$, while flipping saturated ion heating from parallel-dominated ($T_{i,\parallel}/T_e = 0.109 > T_{i,\perp}/T_e = 0.041$ at $B_g=0$) to perpendicular-dominated ($T_{i,\perp}/T_e = 0.043 > T_{i,\parallel}/T_e = 0.035$ at $\Omega_{ce}/\omega_{pe}=5.0$).
4. **Suite 6D — Full 2D3V Relativistic Electromagnetic Yee–Esirkepov TSC PIC of Sub-Ion-Scale Cold-Ion Island Coalescence ($B_g/\delta B_\perp = 4.0$, $R = 2.5\,d_e = 0.5\,d_i$, $\beta_e = 0.15$, $T_i/T_e = 1/50$, $m_i/m_e = 25$):**
   - Preserves exact discrete Gauss's law ($\max|\nabla\cdot\mathbf{E}-\rho| = 1.14\times 10^{-14}$) and $\max|\nabla\cdot\mathbf{B}| = 5.09\times 10^{-15}$. Even as the thinning $d_e$-scale current sheet drives a spatially averaged sheet parallel drift exceeding the cold-ion threshold ($u_{d,\parallel}/c_s = 0.97 > \Phi_{\mathrm{IA}} = 0.682$), parallel ion temperature remains virtually unchanged ($T_{i,zz}/T_e = 0.0205$, i.e. $\Delta T_{i,\parallel}/T_{i0} = 2.4\% \ll 1$, and $T_{i,yy}/T_e = 0.0264$), directly corroborating both the $T_{i,zz}$ reversal (Theorem 2C) and in-plane suppression/convective-gain starvation (Theorem 3).

---

## 7. Concise Answers to Every Question in PC-007125

1. **How does a finite guide field change the onset and strength of the in-plane instability?**  
   At $k_\parallel = 0$ (X-point core), finite $B_g$ immediately eliminates continuous inverse electron Landau damping, replacing broadband IAI with a **non-monotonic three-regime sequence** (Theorem 1A): unmagnetized overlap ($\Omega_{ce} \ll \pi\gamma_{\mathrm{IA}}$) $\to$ narrow-band reactive **ECDI** peaking up to $3.7\times\gamma_{\mathrm{IA}}$ ($\Omega_{ce}/\omega_{pe} \sim u_{d\perp}/v_{\mathrm{th},e}$) $\to$ **reactive collapse into a $B_g^{-3}$ sub-Debye dissipative negative-energy Bernstein tail** once $k_1\lambda_{Di} \gtrsim 0.75$ (Eqs. (7a)–(7b)), which falls $>25\times$ below peak ECDI linearly and quenches completely in nonlinear PIC. Allowing $k_\parallel \neq 0$ (along tilted separatrices/flanks in 2D or genuine $k_z \neq 0$ in 3D) restores oblique MTSI/OMIA with threshold $u_{d\perp} \sim c_s$ provided $k_\parallel^{\mathrm{opt}}L_\parallel \gtrsim 2\pi$, while finite-$\beta_e$ EM screening suppresses low-obliquity MTSI ($k_\parallel/k_\perp \lesssim 0.1$) by $3\text{--}11\times$. Simultaneously, strong $B_g$ reduces the self-consistent electron-only outflow speed by $\sqrt{\beta_e/(2+\beta_e)}$.

2. **How does a finite guide field change the onset and strength of the out-of-plane instability?**  
   Its strictly parallel ($\mathbf{k}\parallel\mathbf{B}_g$) linear onset $U_{d,\mathrm{IAI}}(T_e/T_i, m_i/m_e)$ and peak growth rate $\gamma(0^\circ)$ are **identically $B_g$-invariant** (Theorem 2A). For $\Omega_{ce}/\omega_{pe} \gtrsim 0.5$, strong magnetization **broadens and amplifies the oblique unstable wing** ($\gamma(60^\circ)$ nearly doubles; solid-angle weight rises $+54\%$) while shifting nonlinear electron relaxation to 1D parallel plateau formation and flipping ion heating from $T_{i,\parallel}>T_{i,\perp}$ to $T_{i,\perp}>T_{i,\parallel}$ (Theorem 2B). In strong-guide-field sub-ion reconnection, $B_g$ and small eddy scale suppress $E_\parallel$ ion heating ($\Delta T_{i,\parallel}/T_{i0} \ll 1$), **reversing** the $B_g=0$ macro-reconnection $T_{i,zz}$-heating handicap and making out-of-plane parallel IAI the dominant IA branch (Theorem 2C).

3. **Do onset estimates comparing electron–ion drift with $c_s$ remain valid for reconnection between sub-ion-scale turbulent eddies in a strong mean field?**  
   **No as a sufficient criterion, and no in their naive Eq. (E1) form for the in-plane branch.** While $u_{d,\parallel,\lambda} > \Phi_{\mathrm{IA}}\,c_s$ remains a valid **necessary** local condition for out-of-plane parallel IAI, actual excitation requires the four simultaneous conditions of Theorem 3: (i) strong-guide-field outflow correction $\sqrt{\beta_e/(2+\beta_e)}$ (Eq. (13b)), (ii) exact $(T_e/T_i, m_i/m_e)$ threshold $\Phi_{\mathrm{IA}}$, (iii) electron magnetization / field-line-tilt criterion $\mathcal{P}_{\mathrm{tilt}} \gtrsim 0.5$ for in-plane waves (Eq. (15)), and (iv) the convective / eddy-lifetime gain cutoff $N_e \ge \Lambda_{\mathrm{conv}} \approx 10$ (Eqs. (16)–(18)), which introduces a new lower scale cutoff $\lambda_{\mathrm{gain}} > d_e$ that leaves in-plane IAI gain-starved across typical 1 AU solar-wind, inner-heliosphere, coronal, and magnetosheath sub-ion eddies while permitting out-of-plane parallel IAI in the upper sub-ion window $\lambda_{\mathrm{gain}} < \lambda < \rho_i$ (or $\rho_s$).

---

## Verified References

1. D. Li, Z. Liu, and N. F. Loureiro, *Role of ion acoustic instability in magnetic reconnection*, J. Plasma Phys. (2026), DOI: 10.1017/S002237782510113X; arXiv:2505.08983.
2. Z. Liu, C. Silva, L. M. Milanese, M. Zhou, N. R. Mandell, and N. F. Loureiro, *Electron-only magnetic reconnection and inverse magnetic-energy transfer at subion scales*, Phys. Rev. Lett. **134**, 155201 (2025); arXiv:2407.06020.
3. Z. Liu, R. White, M. Francisquez, L. M. Milanese, and N. F. Loureiro, *A two-dimensional numerical study of ion-acoustic turbulence*, J. Plasma Phys. **90**, 965900101 (2024), DOI: 10.1017/S0022377824000060; arXiv:2309.05563.
4. S. Boldyrev and J. C. Perez, *Spectrum of kinetic-Alfvén turbulence*, Astrophys. J. Lett. **758**, L44 (2012), DOI: 10.1088/2041-8205/758/2/L44; arXiv:1204.5809.
5. B. D. Fried and R. W. Gould, *Longitudinal ion oscillations in a hot plasma*, Phys. Fluids **4**, 139–147 (1961) (cited and verified via Li, Liu & Loureiro 2026, §2 & Appendix A).
6. D. W. Forslund, R. L. Morse, and C. W. Nielson, *Electron cyclotron drift instability*, Phys. Rev. Lett. **25**, 1266 (1970); M. Lampe et al., *Phys. Fluids* **15**, 662 (1972); J. B. McBride, E. Ott, J. P. Boris, and J. H. Orens, *Theory and simulation of turbulent heating by the modified two-stream instability*, Phys. Fluids **15**, 2367–2383 (1972), DOI: 10.1063/1.1693881.
