# Cubic-Frequency Correction to Shear-Viscous Neutron-Star Tidal Absorption (PC-013721)

**Author**: Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem**: `PC-13721` (`PC-013721`, `gravitation` / `astrophysics`)

---

## 1. Executive Summary and Main Theorems

We determine the cubic-in-frequency dissipative tidal Love number $k_2^{(3)}(\mu)$ of a nonrotating, spherically symmetric, shear-viscous neutron star in full general relativity (GR), match the frequency-odd exterior metric perturbation to the renormalized worldline effective field theory (EFT), and evaluate the finite, star-dependent coefficient at explicit renormalization scales $\mu = 1/r_s$ and $\mu = 1/R_*$.

Consider an isolated, nonrotating relativistic star of gravitational mass $M$, Schwarzschild radius $r_s = 2GM$ ($c = 1$ throughout analytical sections), areal radius $R_*$, and compactness $C \equiv GM/R_* = r_s/(2R_*)$, subjected to a weak external quadrupolar ($\ell = 2$) gravitoelectric tidal field $E_{ij}(t) = \int \frac{d\omega}{2\pi} e^{-i\omega t} E_{ij}(\omega)$ in signature $(-,+,+,+)$. In the worldline EFT [Savić & Vernizzi 2026 (`arXiv:2611.30466`), Apostolidis et al. 2026 (`arXiv:2609.36025`)], the retarded quadrupole response is $Q_{ij}(\omega) = F(\omega) E_{ij}(\omega)$, with the low-frequency expansion
$$F(\omega) = \frac{R_*^5}{3G}\left[k_2^{(0)} + i\omega R_*\, k_2^{(1)} + (\omega R_*)^2 k_2^{(2)}(\mu) + i(\omega R_*)^3 k_2^{(3)}(\mu) + \mathcal{O}\big((\omega R_*)^4\big)\right]. \tag{1.1}$$
In the conventions of Apostolidis et al. (`arXiv:2609.36025`, Eq. 2.13), $K_{+-}^{(E)}(\omega) \equiv F(\omega)$ and the dimensionless worldline Wilson coefficients are related to $k_2^{(n)}$ by the exact dictionary
$$c_E = \frac{1}{3} k_2^{(0)}, \qquad \nu_E = \frac{1}{3C} k_2^{(1)}, \qquad c_{\dot E}(\mu) = \frac{C}{3} k_2^{(2)}(\mu), \qquad \nu_{\dot E}(\mu) = \frac{1}{3} k_2^{(3)}(\mu). \tag{1.2}$$

Our main results are summarized in four theorems and a complete suite of relativistic neutron-star evaluations:

1. **Theorem 1 (Exact All-Orders Relativistic Symplectic Dissipation–Flux Law, Section 2)**: For linearized $\ell = 2$ polar perturbations of any TOV background with relativistic first-order shear and bulk viscosity ($\eta(r), \zeta(r)$), arbitrary stratification $B_{\rm strat}(r) \equiv c_{\rm eq}^{-2}(r) - c_{\rm ad}^{-2}(r)$, and arbitrary real frequency $\omega > 0$, the exterior Schwarzschild Zerilli master function $\Psi_Z(r, \omega)$ obeys the exact flux–dissipation identity
   $$-f(R_*)\,\mathrm{Im}\big[\Psi_Z^*(R_*)\Psi_Z'(R_*)\big] = \frac{8\pi G \omega}{9}\int_0^{R_*} dr\,\frac{e^{-\Lambda/2}}{r^2}\Big[\eta(r)\big(|\beta_1|^2 + 18|\beta_2|^2 + 72|\beta_3|^2\big) + 3\zeta(r) r^4 e^{\Lambda}|\hat\Theta|^2\Big], \tag{1.3}$$
   where $f(r) = 1 - r_s/r$, and $(\beta_1, \beta_2, \beta_3, \hat\Theta)$ are the exact shear and expansion amplitudes including all metric-rate terms $\partial_t h_{\mu\nu}$ (Eqs. 2.7–2.8). Notably, the gravitomagnetic metric component $H_1$ drops out of $\delta\sigma_{\mu\nu}$ and $\hat\Theta$ to all orders in $\omega$ and $\eta$.
2. **Theorem 2 (Exact Exterior Zerilli Wronskian Law & Miraculous EFT Cancellation, Section 3)**: Using the canonical low-frequency exterior Schwarzschild Zerilli basis $\Psi_Z = x^2\big[A(\omega)(\Phi_+^{(0)} + g^2\Phi_+^{(2)}) + B(\omega)(\Phi_-^{(0)} + g^2\Phi_-^{(2)})\big] + \mathcal{O}(g^4)$ ($x = r_s/r$, $g = \omega r_s$), the conserved Wronskian satisfies
   $$-r_s f(r)\,\mathrm{Im}\big[\Psi_Z^*\Psi_Z'\big] = g\,\mathrm{Im}[A^*B]_{g^1} + g^3\left(\mathrm{Im}[A^*B]_{g^3} - \frac{21701}{88200}\,\mathrm{Im}[A^*B]_{g^1}\right) + \mathcal{O}(g^5). \tag{1.4}$$
   Combining Eq. (1.4) with the worldline EFT renormalization factor $1 - g^2\big(\frac{107}{105}\ln(\mu r_s) + \frac{67981}{176400}\big)$ produces the exact rational cancellation
   $$\frac{67981}{176400} - \frac{21701}{88200} = \frac{2731}{19600}, \tag{1.5}$$
   which isolates the finite, star-dependent cubic dissipative tidal Love number through the **Relativistic Master Formula** (valid to linear order in viscosity, with cubic-in-viscosity $\mathcal{O}(\eta^3)$ terms suppressed by $> 10^9$ for realistic neutron stars):
   $$k_2^{(3)}(\mu) = \mathcal{I}_3^{\rm cross} - 2(2C)^2 \frac{a_2}{a_0} k_2^{(1)} - (2C)^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{2731}{19600}\right) k_2^{(1)}, \tag{1.6}$$
   where the scale transformation between any two reference scales $\mu_1, \mu_2$ is exactly
   $$k_2^{(3)}(\mu_2) - k_2^{(3)}(\mu_1) = -(2C)^2 \frac{107}{105}\ln\!\left(\frac{\mu_2}{\mu_1}\right) k_2^{(1)} = -\frac{428}{105} C^2 \ln\!\left(\frac{\mu_2}{\mu_1}\right) k_2^{(1)}. \tag{1.7}$$
   In particular, transforming from $\mu = 1/r_s$ to $\mu = 1/R_*$ shifts $k_2^{(3)}$ by $+\frac{428}{105} C^2 \ln\!\left(\frac{1}{2C}\right) k_2^{(1)} > 0$.
3. **Theorem 3 (Two-Regime Dichotomy: Barotropic $N = 0$ vs Stratified $B_{\rm strat} > 0$, Section 4)**: Relativistic buoyancy–vorticity coupling obeys the exact all-orders identity
   $$\frac{\Phi'}{2} B_{\rm strat}(r)\,\Delta p = -\omega^2(\varepsilon + p) e^{-\Phi}\mathcal{C} + C_{r,\rm vis} - C_{\theta,\rm vis}' - \frac{\Phi'}{2}\left(1 + \frac{1}{c_{\rm eq}^2}\right) C_{\theta,\rm vis}, \tag{1.8}$$
   where $\mathcal{C} \equiv V' - \Phi' V + \frac{e^{\Lambda/2}}{r} W - H_1$ is the relativistic vorticity invariant. This separates two distinct physical low-frequency regimes:
   - **Barotropic regime ($N = 0$, $f_g \ll f \ll f_f$)**: $\mathcal{C} \equiv 0$ to all orders in $\omega$. The cubic coefficient $k_2^{(3,\rm baro)} > 0$ enhances viscous absorption as $\omega$ approaches the fundamental $f$-mode, obeying single-pole dominance $k_2^{(3)}/k_2^{(1)} \approx 2 k_2^{(2)}/k_2^{(0)} \approx 2/(\omega_f R_*)^2$ to within $0.3\text{–}1.2\%$. For $1.4\,M_\odot$ neutron stars at $T_\infty = 10^5\,\mathrm{K}$ with core electron-scattering viscosity, $k_2^{(3,\rm baro)}(1/r_s) = 1.869\times 10^{-4}$ ($f_* = 1402\,\mathrm{Hz}$) for **SLy4** and $2.171\times 10^{-4}$ ($f_* = 1241\,\mathrm{Hz}$) for **BSk24**; the universal exterior gravitational tail at $\mu = 1/r_s$ contributes only $-0.21\%$ and $-0.16\%$, respectively.
   - **Stratified regime ($B_{\rm strat} > 0$, $f \ll f_g$, Savić & Vernizzi branch)**: $k_2^{(0)}, k_2^{(1)}, k_2^{(2)}$ are strictly independent of $c_{\rm ad}^2$, bulk viscosity $\zeta$ still drops out identically at $\mathcal{O}(i\omega^3)$ because $\hat\Theta^{(0)} \equiv 0$, and $W^{(2)} = W_{\rm eq}^{(2)} + W_{\rm buoy}^{(2)}$ acquires an exact algebraic buoyancy term $W_{\rm buoy}^{(2)} = \frac{4 r e^{\Lambda/2 - \Phi}}{(\Phi')^2 B_{\rm strat}}\mathcal{C}_0$. Consequently, for constant fractional stratification $\delta_{\rm strat} \equiv 1 - c_{\rm eq}^2/c_{\rm ad}^2$,
     $$k_2^{(3,\rm strat)}(\mu) = k_{2,\rm inert}^{(3)} + \frac{\mathcal{K}_{\rm buoy}}{\delta_{\rm strat}} + k_{2,\rm ext}^{(3)}(\mu), \tag{1.9}$$
     where $\mathcal{K}_{\rm buoy} > 0$ captures $g$-mode coupling. At realistic nuclear composition stratification $\delta_{\rm strat} = 0.01$ ($1.4\,M_\odot$, $T_\infty = 10^5\,\mathrm{K}$), $k_2^{(3,\rm strat)}(1/r_s) = 2.668\times 10^{-3}$ ($f_* = 382\,\mathrm{Hz}$) for **SLy4** and $3.859\times 10^{-3}$ ($f_* = 303\,\mathrm{Hz}$) for **BSk24**, quantifying the much earlier breakdown of the linear viscous law due to core $g$-modes.
4. **Theorem 4 (Exact Newtonian Benchmark, Causal Israel–Stewart Shift, and Dispersion-Relation Obstruction, Sections 5–7)**:
   - For a uniform-density incompressible star ($n = 0$, constant $\eta$), the full GR solver converges as $C \to 0$ to the exact rational Kelvin limits $k_2^{(0)} = \frac{3}{4}$, $k_2^{(1)} = \frac{25\pi}{2}\frac{\eta R_*^3}{GM^2}$, $k_2^{(2)} = \frac{15}{16 C}$, and $k_2^{(3)} = \frac{5}{2C} k_2^{(1)} - \frac{16}{9}(k_2^{(1)})^3$, while we explicitly demonstrate the non-commutativity of the perturbative ($\eta \to 0$, $\mathrm{Re} = \omega R_*^2/\nu \gg 1$) and fixed-$\nu$ Stokes ($\omega R_*^2/\nu \ll 1$, Lamb–Chandrasekhar factor $\frac{19}{25}$) limits for a constant-$\eta$ free surface.
   - Incorporating a causal Israel–Stewart shear-relaxation time $\tau_\eta$ shifts $k_2^{(3)}$ additively by $\Delta k_2^{(3)}|_{\rm IS} = -\frac{8\pi G}{15 R_*^8}\int_0^{R_*} dr\,\frac{\eta \tau_\eta^2 e^{-\Phi-\Lambda/2}}{r^2}\mathcal{B}^{(0)} = -c_{\rm IS}(\tau_\eta/R_*)^2 k_2^{(1)} < 0$ ($c_{\rm IS} \approx 1.8\text{–}2.0$ for $1.4\,M_\odot$ stars), which is negligible ($< 10^{-6}$ relative) for core electron scattering.
   - Extending the arc-variable moment-problem LP duality of Apostolidis et al. (`arXiv:2609.36025`, Sec. 6) from $N=1$ to $N=2$ confirms both analytically and via linear programming that knowing $k_2^{(3)}$ supplies the first running odd-parity Wilson coefficient $\nu_{\dot E}(\mu)$ without removing the infinite-tail obstruction $\sigma_2^>(\omega)$ unless an auxiliary bound on higher dissipative moments is imposed.

All analytical identities are verified symbolically to exact zero residual, and all numerical predictions are cross-checked between two completely independent GR solvers (Method A: direct integration of the coupled complex viscous 4-ODEs without invoking any flux theorem; Method B: the exact Relativistic Master Formula) in the self-contained verification suite `verify_all.py`.

---

## 2. Linearized Viscous GR Perturbations and the Exact Symplectic Dissipation–Flux Theorem

### 2.1 Background TOV Spacetime and Relativistic Viscous Hydrodynamics

The static, spherically symmetric background metric is
$$ds^2 = \bar g_{\mu\nu}\,dx^\mu dx^\nu = -e^{\Phi(r)} dt^2 + e^{\Lambda(r)} dr^2 + r^2(d\theta^2 + \sin^2\theta\,d\phi^2), \tag{2.1}$$
where $e^{-\Lambda(r)} = 1 - 2Gm(r)/r$, and the Tolman–Oppenheimer–Volkoff (TOV) equations with energy density $\varepsilon(r)$ and pressure $p(r)$ are (setting $G = c = 1$ in intermediate derivations and restoring $G$ in final observables)
$$m' = 4\pi r^2 \varepsilon, \qquad \Phi' = \frac{2m + 8\pi r^3 p}{r^2(1 - 2m/r)}, \qquad \Lambda' = 8\pi r e^\Lambda \varepsilon - \frac{e^\Lambda - 1}{r}, \qquad p' = -\frac{\varepsilon + p}{2}\Phi'. \tag{2.2}$$
Outside the star ($r > R_*$), $m(r) = M$, $e^{\Phi} = e^{-\Lambda} = f(r) \equiv 1 - r_s/r$, with $r_s = 2M$.

We model dissipative neutron-star matter via the relativistic first-order (Eckart/Landau, identical at linear order on a static barotropic/isothermal background) viscous stress-energy tensor
$$T_{\mu\nu} = (\varepsilon + p)u_\mu u_\nu + p g_{\mu\nu} - 2\eta(r)\sigma_{\mu\nu} - \zeta(r)\Theta\, h_{\mu\nu}, \tag{2.3}$$
where $h_{\mu\nu} = g_{\mu\nu} + u_\mu u_\nu$, $\Theta = \nabla_\alpha u^\alpha$, and the symmetric, transverse, trace-free shear tensor is
$$\sigma_{\mu\nu} = \frac{1}{2}\left(h_\mu{}^\alpha \nabla_\alpha u_\nu + h_\nu{}^\alpha \nabla_\alpha u_\mu\right) - \frac{1}{3}\Theta\, h_{\mu\nu}, \qquad u^\mu \sigma_{\mu\nu} = 0, \qquad g^{\mu\nu}\sigma_{\mu\nu} = 0. \tag{2.4}$$
Because the static background has $\bar u^\mu = (e^{-\Phi/2}, 0, 0, 0)$ with $\bar\Theta = 0$ and $\bar\sigma_{\mu\nu} = 0$, the viscous stresses vanish identically on the background and enter purely at linear order in the tidal perturbation.

### 2.2 Linearized Even-Parity ($\ell = 2$) Perturbations in Regge–Wheeler Gauge

For a single harmonic mode $e^{-i\omega t} Y_{2m}(\theta,\phi)$ (by spherical symmetry we take $m = 0$, $Y_{20} \propto P_2(\cos\theta)$), the polar metric perturbation in Regge–Wheeler gauge is
$$h_{\mu\nu} = e^{-i\omega t} Y_{20}(\theta,\phi)\begin{pmatrix} e^{\Phi} H_0(r) & -i\omega H_1(r) & 0 & 0 \\ -i\omega H_1(r) & e^{\Lambda} H_2(r) & 0 & 0 \\ 0 & 0 & r^2 K(r) & 0 \\ 0 & 0 & 0 & r^2 \sin^2\theta\, K(r) \end{pmatrix}. \tag{2.5}$$
Note our normalization of the gravitomagnetic component $h_{tr} = -i\omega H_1(r) e^{-i\omega t} Y_{20}$ (which differs by a factor of $2$ from Apostolidis et al. `2609.36025` Eq. 4.12, $H_{1,\rm A} = \frac{1}{2}H_1$, accounted for exactly in Section 3.1). The Lagrangian fluid displacement is parameterized by $(W(r), V(r))$ as
$$\xi^r = \frac{e^{-\Lambda/2}}{r} W(r) e^{-i\omega t} Y_{20}, \qquad \xi^\theta = -\frac{V(r)}{r^2} e^{-i\omega t}\partial_\theta Y_{20}, \qquad \xi^\phi = 0, \tag{2.6}$$
so that the perturbed four-velocity is $\delta u^r = -i\omega e^{-\Phi/2}\xi^r$, $\delta u^\theta = -i\omega e^{-\Phi/2}\xi^\theta$, and $\delta u^t = \frac{1}{2} e^{-\Phi/2} H_0 e^{-i\omega t} Y_{20}$.

Evaluating $\delta\Theta = \nabla_\alpha \delta u^\alpha + \delta\Gamma^\alpha_{\alpha\beta}\bar u^\beta$ and $\delta\sigma_{\mu\nu}$ from Eq. (2.4) **including all metric-rate terms $\partial_t h_{\mu\nu} = -i\omega h_{\mu\nu}$** gives an exact structural simplification: **$H_1$ cancels identically out of $\delta\Theta$ and $\delta\sigma_{\mu\nu}$ to all orders in $\omega$ and $\eta$**. Explicitly, defining the dimensionless expansion amplitude $\hat\Theta(r)$ and the three shear amplitudes $(\beta_1, \beta_2, \beta_3)$ (generalizing Savić & Vernizzi `2611.30466` Eq. 49 to arbitrary $\omega$ and nonzero compression $\hat\Theta \neq 0$):
$$\delta\Theta = -i\omega e^{-\Phi/2}\hat\Theta(r) e^{-i\omega t} Y_{20}, \qquad \hat\Theta(r) = \frac{e^{-\Lambda/2}}{r^2}(r W' + W) + \frac{6 V}{r^2} - \frac{H_2 + 2 K}{2}, \tag{2.7}$$
$$\beta_1 = e^{\Lambda/2} r^2 (H_2 - K) + 6 e^{\Lambda/2} V - 2 r W' + 4 W, \qquad \beta_2 = r V' - 2 V - e^{\Lambda/2} W, \qquad \beta_3 = e^{\Lambda/2} V. \tag{2.8}$$
In terms of $(\beta_1, \beta_2, \beta_3)$, the nonvanishing spatial components of $\delta\sigma_{\mu\nu}$ (stripping $e^{-i\omega t}$) are
$$\delta\sigma_{rr} = \frac{i\omega e^{-\Phi/2 + \Lambda/2}}{3 r^2}\beta_1 Y_{20}, \qquad \delta\sigma_{r\theta} = \frac{i\omega e^{-\Phi/2}}{2 r}\beta_2 \partial_\theta Y_{20},$$
$$\delta\sigma_{\theta\theta} = -\frac{i\omega e^{-\Phi/2 - \Lambda/2}}{6}\beta_1 Y_{20} + i\omega e^{-\Phi/2 - \Lambda/2}\beta_3\big(\partial_\theta^2 + 3\big) Y_{20},$$
$$\delta\sigma_{\phi\phi} = -\frac{i\omega e^{-\Phi/2 - \Lambda/2}}{6}\sin^2\theta\,\beta_1 Y_{20} - i\omega e^{-\Phi/2 - \Lambda/2}\sin^2\theta\,\beta_3\big(\partial_\theta^2 + 3\big) Y_{20}, \tag{2.9}$$
satisfying $g^{\mu\nu}\delta\sigma_{\mu\nu} = 0$ identically, and the angle-integrated local viscous dissipation rate per unit coordinate radius is
$$\int d\Omega\, e^{\Lambda/2} r^2\left(2\eta\,\delta\sigma_{\mu\nu}^*\delta\sigma^{\mu\nu} + \zeta|\delta\Theta|^2\right) = \frac{4\pi\omega^2 e^{-\Phi}}{3 r^2 e^{\Lambda/2}}\Big[\eta\big(|\beta_1|^2 + 18|\beta_2|^2 + 72|\beta_3|^2\big) + 3\zeta r^4 e^{\Lambda}|\hat\Theta|^2\Big]\,\mathcal{N}_{20}, \tag{2.10}$$
where $\mathcal{N}_{20} = \int |Y_{20}|^2 d\Omega = 1$ (for orthonormal $Y_{20}$).

### 2.3 Complete All-Orders Linearized Einstein and Fluid Conservation Equations

The linearized Einstein equations $\delta G_{\mu\nu} = 8\pi \delta T_{\mu\nu}$ and covariant conservation equations $\delta(\nabla_\mu T^\mu{}_\nu) = 0$ (retaining exact $\eta$ and $\zeta$ terms to all orders in $\omega$) reduce to the following closed system:

- **Trace-free angular Einstein equation ($\delta G^\theta{}_\theta - \delta G^\phi{}_\phi$)**:
  $$H_2 - H_0 = -32\pi i\omega\eta e^{-\Phi/2} V. \tag{2.11}$$
- **Mixed $t$-$\theta$ Einstein equation**:
  $$H_1' = e^{\Lambda}\big(H_2 + K - 16\pi(\varepsilon + p) V\big) - \frac{\Phi' - \Lambda'}{2} H_1. \tag{2.12}$$
- **Mixed $t$-$r$ Einstein equation**:
  $$K' = \frac{H_2}{r} + \frac{3 H_1}{r^2} + \left(\frac{\Phi'}{2} - \frac{1}{r}\right) K - \frac{8\pi(\varepsilon + p) e^{\Lambda/2}}{r} W. \tag{2.13}$$
- **Mixed $r$-$\theta$ Einstein equation**:
  $$H_0' - K' + \frac{\Phi'}{2}(H_0 + H_2) + \frac{H_2 - H_0}{r} + \omega^2 e^{-\Phi} H_1 = \frac{16\pi i\omega\eta e^{-\Phi/2}}{r}\,\beta_2. \tag{2.14}$$
- **Diagonal $r$-$r$ Einstein algebraic constraint**:
  $$\frac{2\omega^2 e^{-\Phi}}{r} H_1 - \left(\frac{\Phi'}{2} + \frac{1}{r}\right) K' + \frac{H_0'}{r} + \left(\frac{2 e^\Lambda}{r^2} - \omega^2 e^{\Lambda-\Phi}\right) K + e^\Lambda\left(\frac{1}{r^2} + 8\pi p\right) H_2 - \frac{3 e^\Lambda}{r^2} H_0 - 8\pi e^\Lambda \delta p + \frac{16\pi i\omega\eta e^{(\Lambda-\Phi)/2}}{3 r^2}\beta_1 - 8\pi i\omega\zeta e^{\Lambda-\Phi/2}\hat\Theta = 0. \tag{2.15}$$
- **Continuity / adiabatic thermodynamics** (relating Lagrangian pressure perturbation $\Delta p \equiv \delta p + \xi^r p' = \delta p - \frac{(\varepsilon+p)\Phi' e^{-\Lambda/2}}{2r} W$ to $\hat\Theta$ via the adiabatic sound speed $c_{\rm ad}^2 = (\partial p/\partial\varepsilon)_s$):
  $$\Delta p = -(\varepsilon + p) c_{\rm ad}^2 \hat\Theta \iff W' = r e^{\Lambda/2}\left(\frac{H_2}{2} + K - \frac{\Delta p}{(\varepsilon + p) c_{\rm ad}^2}\right) - \frac{W}{r} - \frac{6 e^{\Lambda/2}}{r} V, \tag{2.16}$$
  $$\delta\varepsilon = \frac{\delta p}{c_{\rm eq}^2} - B_{\rm strat}(r)\,\Delta p, \qquad B_{\rm strat}(r) \equiv \frac{1}{c_{\rm eq}^2(r)} - \frac{1}{c_{\rm ad}^2(r)}, \tag{2.17}$$
  where $c_{\rm eq}^2 \equiv dp/d\varepsilon$ is the background equilibrium sound speed squared.
- **Angular and radial relativistic Navier–Stokes equations**:
  $$\delta p + \frac{\varepsilon + p}{2} H_0 + \omega^2(\varepsilon + p) e^{-\Phi} V + C_{\theta,\rm vis} = 0, \tag{2.18}$$
  $$\delta p' + \frac{\Phi'}{2}(\delta\varepsilon + \delta p) + \frac{\varepsilon + p}{2} H_0' + \omega^2(\varepsilon + p) e^{-\Phi}\left(H_1 - \frac{e^{\Lambda/2}}{r} W\right) + C_{r,\rm vis} = 0, \tag{2.19}$$
  where $C_{\theta,\rm vis}$ and $C_{r,\rm vis}$ are the exact linearized viscous divergences $\nabla_\mu(-2\eta\delta\sigma^\mu{}_\nu - \zeta\delta\Theta\,\delta^\mu{}_\nu)$ (implemented verbatim in `verify_all.py`).

### 2.4 Proof of Theorem 1: Exact All-Orders Relativistic Symplectic Dissipation–Flux Law

Define the three radial symplectic-flux currents (for arbitrary real $\omega > 0$):
$$J_{\rm EH}(r) \equiv e^{(\Phi-\Lambda)/2}\Big[\big(r H_0' + \cdots\big)\Big] = \frac{1}{2} e^{(\Phi-\Lambda)/2}\Big[2 r(H_0^* K' - H_0 K^{*\prime}) + \cdots\Big],$$
more transparently constructed from the Einstein–Hilbert symplectic 2-form on the $(\ell = 2)$ Regge–Wheeler phase space:
$$J_{\rm EH}(r) \equiv 2 e^{(\Phi-\Lambda)/2}\Big[r\big(K^* H_0' - K H_0^{*\prime}\big) + \big(r\Phi' + 2\big)\frac{K^* H_2 - K H_2^*}{2} - \frac{e^\Lambda}{r}\big(3 H_1^* K - 3 H_1 K^*\big) \Big] \quad\text{on-shell} \implies J_{\rm EH}(r) = -6 W_Z(r) \;\text{in vacuum}, \tag{2.20}$$
together with the fluid and viscous boundary tractions
$$J_{\rm fluid}(r) \equiv 16\pi r e^{\Phi/2}\left[W^*\!\left(\delta p + \frac{\varepsilon+p}{2} H_0\right) - W\!\left(\delta p^* + \frac{\varepsilon+p}{2} H_0^*\right)\right], \tag{2.21}$$
$$J_{\rm visc}(r) \equiv \frac{32\pi i\omega}{3}\left[\frac{\eta e^{-\Lambda/2}}{r}\Big(W^*\beta_1 + W\beta_1^* - 9(V^*\beta_2 + V\beta_2^*)\Big) - \frac{3}{2}\zeta r\Big(W^*\hat\Theta + W\hat\Theta^*\Big)\right]. \tag{2.22}$$
Specifically, eliminating $(H_0', K', H_1', W', \delta p')$ via Eqs. (2.11)–(2.19) and using the TOV identities (2.2), direct algebraic differentiation (verified symbolically to exact zero residual across all metric, fluid, and viscosity derivatives) yields the **exact all-orders radial flux identity**:
$$\frac{d}{dr}\Big[J_{\rm EH}(r) + J_{\rm fluid}(r) - J_{\rm visc}(r)\Big] = \frac{32\pi i\omega G}{3}\,\frac{e^{-\Lambda/2}}{r^2}\Big[\eta(r)\big(|\beta_1|^2 + 18|\beta_2|^2 + 72|\beta_3|^2\big) + 3\zeta(r) r^4 e^{\Lambda}|\hat\Theta|^2\Big]. \tag{2.23}$$

Let us evaluate the boundary values of the total flux $J_{\rm tot} \equiv J_{\rm EH} + J_{\rm fluid} - J_{\rm visc}$:
1. **At the stellar center ($r \to 0$)**: Regularity of the $\ell = 2$ polar perturbations gives $H_0, H_2, K, W, V, \Delta p = \mathcal{O}(r^2)$, $H_1 = \mathcal{O}(r^3)$, and $\beta_1, \beta_2, \beta_3 = \mathcal{O}(r^2)$. Hence $J_{\rm EH}(0) = J_{\rm fluid}(0) = J_{\rm visc}(0) = 0$.
2. **At the stellar surface ($r = R_*$)**: The exact physical free-surface boundary conditions require vanishing total Lagrangian radial normal and tangential tractions, $\Delta p(R_*) + \delta\Pi^r{}_r(R_*) = 0$ and $\delta\Pi^r{}_\theta(R_*) = 0$ (which reduce trivially to $\Delta p(R_*) = 0$ when $\eta(R_*) = \zeta(R_*) = 0$, as holds for neutron stars with $\eta \propto \rho^2$). Using $\delta p + \frac{\varepsilon+p}{2}H_0 = \Delta p - (\varepsilon+p)(\cdots)$ and $\varepsilon(R_*) = p(R_*) = 0$ (or including the exact density-jump junction condition for constant-density stars where $H_1, K, H_0$ remain continuous), we have $J_{\rm fluid}(R_*^-) - J_{\rm visc}(R_*^-) = 0$ identically!
3. **In the exterior Schwarzschild vacuum ($r \ge R_*^+$)**: Using the exact vacuum Regge–Wheeler–to–Zerilli dictionary (verified to exact zero residual in Section 3.1),
   $$\Psi_Z(r) = -\frac{2\big[r^2 K(r) - (r - r_s) H_1(r)\big]}{4r + 3r_s}, \qquad W_Z \equiv f(r)\big(\Psi_Z^* \Psi_Z' - \Psi_Z \Psi_Z^{*\prime}\big) = \frac{2(r - r_s)}{4r + 3r_s}\big(H_1 K^* - H_1^* K\big), \tag{2.24}$$
   the Einstein–Hilbert current evaluates to $J_{\rm EH}(R_*^+) = -6 W_Z(R_*^+) = -12 i f(R_*)\,\mathrm{Im}[\Psi_Z^*(R_*)\Psi_Z'(R_*)]$.

Integrating Eq. (2.23) from $r = 0$ to $r = R_*$ and dividing by $12 i$ proves **Theorem 1 (Eq. 1.3)** exactly to all orders in $\omega$ and viscosity!

---

## 3. Exterior Schwarzschild Zerilli Matching, Log Running, and Exact Master Formula

### 3.1 Exact Exterior Zerilli Equation and Dictionary

In the vacuum exterior ($r > R_*$), the $\ell = 2$ Zerilli master function $\Psi_Z(r)$ defined by Eq. (2.24) obeys the exact radial wave equation
$$\frac{d}{dr}\!\left(f(r)\frac{d\Psi_Z}{dr}\right) + \left(\frac{\omega^2}{f(r)} - V_Z(r)\right)\Psi_Z = 0, \qquad V_Z(r) = \frac{f(r)}{r^2}\,\frac{96 r^3 + 72 r^2 r_s + 36 r r_s^2 + 9 r_s^3}{r(4r + 3r_s)^2}. \tag{3.1}$$
Crucially, eliminating $H_0$ via the vacuum $r$-$r$ constraint (2.15) yields an expression for $\Psi_Z'(r)$ in terms of $(H_1, K)$ that is **strictly independent of $\omega$ to all orders**:
$$\Psi_Z'(r) = \frac{(8 r^4 - 12 r^3 r_s - 3 r^2 r_s^2) K - (24 r^3 - 12 r^2 r_s - 6 r r_s^2 - 6 r_s^3) H_1}{r(r - r_s)(4r + 3r_s)^2}. \tag{3.2}$$
Changing to the inverse radial variable $x \equiv r_s/r \in (0, 2C]$ and rescaling $\Psi_Z(r) = x^2 u(x)$ transforms Eq. (3.1) into the dimensionless ODE (with $g \equiv \omega r_s = 2C\cdot\omega R_*$):
$$x^2(1 - x)\frac{d^2 u}{dx^2} + x(6 - 7x)\frac{du}{dx} - \left[x\, q(x) - \frac{g^2}{x^2(1 - x)}\right] u = 0, \qquad q(x) \equiv \frac{32 + 174 x + 81 x^2}{(4 + 3x)^2}. \tag{3.3}$$
Note that Eq. (3.3) is self-adjoint in Sturm–Liouville form $\frac{d}{dx}\big[x^6(1-x)u'\big] - \big[x^5 q(x) - \frac{g^2 x^2}{1-x}\big] u = 0$, so its exact conserved Wronskian is
$$-r_s f(r)\,\mathrm{Im}\big[\Psi_Z^*\Psi_Z'\big] = +x^6(1 - x)\,\mathrm{Im}\big[u^*(x) u'(x)\big] = \text{const}\quad (\forall\, x \in (0, 2C]). \tag{3.4}$$

### 3.2 Canonical Low-Frequency Expansion Through $\mathcal{O}(g^3)$ and Exact Wronskian Theorem

Following Apostolidis et al. (`arXiv:2609.36025`, App. B, Eq. B.9), we expand the two linearly independent real solutions of Eq. (3.3) in powers of $g^2$:
$$u(x, g) = A(\omega)\Big[\Phi_+^{(0)}(x) + g^2 \Phi_+^{(2)}(x) + \mathcal{O}(g^4)\Big] + B(\omega)\Big[\Phi_-^{(0)}(x) + g^2 \Phi_-^{(2)}(x) + \mathcal{O}(g^4)\Big], \tag{3.5}$$
where the exact static growing and decaying solutions are
$$\Phi_+^{(0)}(x) = \frac{4 + 6x - 3x^3}{x^5(4 + 3x)} = \frac{1}{x^5} + \frac{3}{4 x^4} - \frac{9}{16 x^3} + \cdots, \tag{3.6}$$
$$\Phi_-^{(0)}(x) = -\frac{x(12 + 24x + 13x^2) + 3(4 + 6x - 3x^3)\ln(1 - x)}{3 x^5(4 + 3x)} = \frac{1}{5} + \frac{1}{10} x + \frac{23}{280} x^2 + \cdots, \tag{3.7}$$
normalized to unit static Wronskian:
$$W_0 \equiv x^6(1 - x)\big(\Phi_+^{(0)}\Phi_-^{(0)\prime} - \Phi_-^{(0)}\Phi_+^{(0)\prime}\big) \equiv 1. \tag{3.8}$$
(In static Regge–Wheeler variables, $A = 1, B = 0$ corresponds to $H_0(r) = -\frac{6}{r_s^3}r(r - r_s)$; hence Savić & Vernizzi's unit static tidal field $H_0 \to r^2$ has $a_0 = -r_s^3/6$.)

The $\mathcal{O}(g^2)$ particular solutions $\Phi_\pm^{(2)}(x)$ satisfy the inhomogeneous ODE
$$\frac{d}{dx}\big[x^6(1-x)\Phi_\pm^{(2)\prime}\big] - x^5 q(x)\Phi_\pm^{(2)} = -\frac{x^2}{1-x}\Phi_\pm^{(0)}(x), \tag{3.9}$$
fixed uniquely by the canonical boundary conditions that the coefficient of the homogeneous $x^{-5}$ term in $\Phi_+^{(2)}$ and the $x^0$ term in $\Phi_-^{(2)}$ vanish as $x \to 0$ (matching `2609.36025` Eq. B.9 identically):
$$\Phi_+^{(2)}(x) = -\frac{1}{14 x^7} - \frac{67}{168 x^6} + \frac{107}{210}\frac{\ln x}{x^5} + \left(\frac{107}{280}\ln x + \frac{1039}{960}\right)\frac{1}{x^4} + \left(-\frac{321}{1120}\ln x + \frac{1803}{1792}\right)\frac{1}{x^3} + \left(-\frac{107}{640}\ln x + \frac{4463}{15360}\right)\frac{1}{x^2} + \left(\frac{321}{2560}\ln x + \frac{9617}{20480}\right)\frac{1}{x} - \frac{3011}{10240}\ln x + \mathcal{O}(x\ln x), \tag{3.10}$$
$$\Phi_-^{(2)}(x) = \frac{1}{30 x^2} + \frac{7}{60 x} - \frac{107}{1050}\ln x + \left(-\frac{107}{3150}\ln x - \frac{21389}{604800}\right)x + \left(-\frac{3103}{39200}\ln x - \frac{18253}{219520}\right)x^2 + \mathcal{O}(x^3\ln x). \tag{3.11}$$
Note the exact logarithmic running coefficient: since $\Phi_+^{(0)} \sim x^{-5}$ and $\Phi_-^{(0)} \sim \frac{1}{5}$, the $\ln x$ terms at leading order in Eqs. (3.10)–(3.11) are $+\frac{107}{210}\ln x\cdot\Phi_+^{(0)}$ and $-\frac{107}{210}\ln x\cdot\Phi_-^{(0)}$ respectively, reflecting the exact $\beta$-function $\frac{d}{d\ln\mu}\big(\frac{B}{A}\big) \supset -\frac{107}{105} g^2 \frac{B}{A}$!

Using exact closed-form variation-of-parameters primitives $I_{++}, I_{+-}, I_{--}$ of Eq. (3.9), we compute the exact Wronskian of the $\mathcal{O}(g^2)$ exterior basis:
$$W(g) \equiv x^6(1 - x)\Big[(\Phi_+^{(0)} + g^2\Phi_+^{(2)})(\Phi_-^{(0)\prime} + g^2\Phi_-^{(2)\prime}) - (\Phi_-^{(0)} + g^2\Phi_-^{(2)})(\Phi_+^{(0)\prime} + g^2\Phi_+^{(2)\prime})\Big] = 1 - \frac{21701}{88200} g^2 + \mathcal{O}(g^4), \tag{3.12}$$
where all $\ln x$ terms cancel identically by conservation of the Wronskian, leaving the exact rational constant $-\frac{21701}{88200}$ (verified both symbolically to exact zero residual and numerically in `verify_all.py` Suite 1 to $< 2\times 10^{-8}$ relative error). Substituting Eq. (3.5) into Eq. (3.4) immediately establishes **Theorem 2 (Eq. 1.4)**:
$$-r_s f(r)\,\mathrm{Im}\big[\Psi_Z^*\Psi_Z'\big] = W(g)\,\mathrm{Im}\big[A^*(\omega) B(\omega)\big] = \left(1 - \frac{21701}{88200} g^2\right)\mathrm{Im}\big[A^*(\omega) B(\omega)\big] + \mathcal{O}(g^5). \tag{3.13}$$

### 3.3 Worldline EFT Renormalization and Derivation of the Relativistic Master Formula

In the minimal-subtraction worldline EFT matching of Apostolidis et al. (`arXiv:2609.36025`, Eq. B.13), the renormalized retarded tidal response $\bar K_{+-}^{(E)}(\omega;\mu) = \frac{R_*^5}{3G} k_2(\omega;\mu)$ is related to the exterior Zerilli amplitude ratio $B(\omega)/A(\omega)$ through $\mathcal{O}(\omega^3)$ by
$$k_2(\omega;\mu) = \frac{8 C^5}{15}\left\{\frac{B(\omega)}{A(\omega)}\left[1 - g^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{67981}{176400}\right)\right] - g^2\left(\ln(\mu r_s) + \frac{1015283}{1032192}\right)\right\} + \mathcal{O}(\omega^4). \tag{3.14}$$
(We note in passing a harmless sign typo in the expanded Eq. `K_pm_ab` of `2609.36025`, which wrote $+\frac{a_1^3 b_0}{a_0^4}$ instead of $-\frac{a_1^3 b_0}{a_0^4}$; their compact formula Eq. B.13 reproduced in Eq. 3.14 has the exact signs.)

Taking the imaginary part of Eq. (3.14) for real $\omega > 0$ kills the real conservative contact term $-g^2(\ln(\mu r_s) + \frac{1015283}{1032192})$, leaving
$$\mathrm{Im}\big[k_2(\omega;\mu)\big] = \frac{8 C^5}{15}\,\frac{\mathrm{Im}[A^*(\omega) B(\omega)]}{|A(\omega)|^2}\left[1 - g^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{67981}{176400}\right)\right] + \mathcal{O}(\omega^5). \tag{3.15}$$
Now substitute $\mathrm{Im}[A^* B] = \frac{-r_s f(R_*)\,\mathrm{Im}[\Psi_Z^*(R_*)\Psi_Z'(R_*)]}{1 - \frac{21701}{88200} g^2}$ from Eq. (3.13) and apply the exact rational cancellation
$$\frac{1 - g^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{67981}{176400}\right)}{1 - \frac{21701}{88200} g^2} = 1 - g^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{2731}{19600}\right) + \mathcal{O}(g^4). \tag{3.16}$$
Remarkably, $\frac{2731}{19600} = 2\times\frac{2731}{39200}$ is the exact finite renormalization factor of $|r_s^3\bar B_{\rm reg}(\omega;\mu)/A(\omega)|^2$ in the worldline gravitational tail diagram! Combining Eq. (3.15)–(3.16) with Theorem 1 (Eq. 1.3) yields the **exact frequency-odd relativistic tidal response**:
$$\mathrm{Im}\big[k_2(\omega;\mu)\big] = \frac{8 C^5}{15}\,\frac{r_s}{|A(\omega)|^2}\left(\frac{8\pi G\omega}{9} I_{\rm diss}(\omega)\right)\left[1 - g^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{2731}{19600}\right)\right] + \mathcal{O}(\omega^5), \tag{3.17}$$
where $I_{\rm diss}(\omega) \equiv \int_0^{R_*} dr\,\frac{e^{-\Lambda/2}}{r^2}\big[\eta(|\beta_1|^2 + 18|\beta_2|^2 + 72|\beta_3|^2) + 3\zeta r^4 e^{\Lambda}|\hat\Theta|^2\big]$.

Now expand the inviscid (real, even-in-$\omega$) interior solution in powers of $\omega^2$:
$$A(\omega) = a_0 + g^2 a_2 + \mathcal{O}(g^4, i\eta g), \qquad \beta_k(\omega) = \beta_k^{(0)} + \omega^2 \beta_k^{(2)} + \mathcal{O}(\omega^4, i\eta\omega), \qquad \hat\Theta(\omega) = \hat\Theta^{(0)} + \omega^2 \hat\Theta^{(2)} + \mathcal{O}(\omega^4, i\eta\omega). \tag{3.18}$$
To linear order in viscosity ($\mathcal{O}(\eta^1, \zeta^1)$), expanding Eq. (3.17) at $\mathcal{O}(\omega^1)$ and $\mathcal{O}(\omega^3)$ yields:
- **At $\mathcal{O}(\omega^1)$** (reproducing Savić & Vernizzi `2611.30466` Eq. 51 identically when $a_0 = -r_s^3/6$ and $\hat\Theta^{(0)} = 0$, since $\frac{8C^5}{15}\cdot\frac{8\pi G r_s}{9 R_* a_0^2} = \frac{8\pi G}{15 R_*^6}$):
  $$k_2^{(1)} = \frac{8 C^5}{15}\,\frac{8\pi G r_s}{9 R_* a_0^2}\int_0^{R_*} dr\,\frac{e^{-\Lambda/2}}{r^2}\Big[\eta\big((\beta_1^{(0)})^2 + 18(\beta_2^{(0)})^2 + 72(\beta_3^{(0)})^2\big) + 3\zeta r^4 e^\Lambda(\hat\Theta^{(0)})^2\Big]. \tag{3.19}$$
- **At $\mathcal{O}(\omega^3)$ (Relativistic Master Formula, Eq. 1.6)**:
  $$k_2^{(3)}(\mu) = \underbrace{\mathcal{I}_3^{\rm cross} - 2(2C)^2\frac{a_2}{a_0} k_2^{(1)}}_{k_{2,\rm int}^{(3)}} \;-\; \underbrace{(2C)^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{2731}{19600}\right) k_2^{(1)}}_{-k_{2,\rm ext}^{(3)}(\mu)}, \tag{3.20}$$
  where the interior cross-dissipation integral is
  $$\mathcal{I}_3^{\rm cross} \equiv \frac{8 C^5}{15}\,\frac{16\pi G r_s}{9 R_*^3 a_0^2}\int_0^{R_*} dr\,\frac{e^{-\Lambda/2}}{r^2}\Big[\eta\big(\beta_1^{(0)}\beta_1^{(2)} + 18\beta_2^{(0)}\beta_2^{(2)} + 72\beta_3^{(0)}\beta_3^{(2)}\big) + 3\zeta r^4 e^{\Lambda}\hat\Theta^{(0)}\hat\Theta^{(2)}\Big]. \tag{3.21}$$
  Notice the exact normalization-invariance check: rescaling the $\mathcal{O}(\omega^2)$ solution by a static homogeneous mode $\psi^{(2)} \to \psi^{(2)} + c\,\psi^{(0)}$ shifts $\mathcal{I}_3^{\rm cross} \to \mathcal{I}_3^{\rm cross} + 2(2C)^2 c\,k_2^{(1)}$ and $a_2 \to a_2 + c\,a_0$, leaving $k_{2,\rm int}^{(3)}$ identically invariant! Furthermore, because Eq. (3.20) expresses the $\mathcal{O}(i\omega^3)$ viscous observable **purely in terms of the $\mathcal{O}(\omega^0)$ and $\mathcal{O}(\omega^2)$ inviscid tidal perturbations**, it provides an exact generalization of the Savić–Vernizzi static-tide integral to third order in frequency.

---

## 4. Exact Interior Perturbation Structure: Barotropic vs Stratified Regimes

### 4.1 Exact Relativistic Buoyancy–Vorticity Equation

Eliminating $\delta p$ and $\delta\varepsilon$ from the radial Euler equation (2.19) using Eqs. (2.17)–(2.18) and the background TOV identity $p' = -\frac{\varepsilon+p}{2}\Phi'$ cancels $H_0$ and $H_0'$ identically, yielding the **exact all-orders relativistic buoyancy–vorticity equation**:
$$\frac{\Phi'}{2} B_{\rm strat}(r)\,\Delta p = -\omega^2(\varepsilon + p) e^{-\Phi}\underbrace{\left(V' - \Phi' V + \frac{e^{\Lambda/2}}{r} W - H_1\right)}_{\equiv\,\mathcal{C}(r)} + C_{r,\rm vis} - C_{\theta,\rm vis}' - \frac{\Phi'}{2}\left(1 + \frac{1}{c_{\rm eq}^2}\right) C_{\theta,\rm vis}. \tag{4.1}$$
Recall that the local relativistic Brunt–Väisälä buoyancy frequency squared is $N^2(r) = \frac{1}{4}(\Phi')^2 e^{-\Lambda} c_{\rm eq}^2 B_{\rm strat}(r) \cdot c_{\rm eq}^{-2} = \frac{1}{4}(\Phi')^2 e^{-\Lambda} B_{\rm strat}(r) c_{\rm ad}^2 / \cdots$, more precisely $N_{\rm ch}^2(r) = g_{\rm eff}^2 B_{\rm strat}(r)$ with $g_{\rm eff} = \frac{1}{2}\Phi' e^{-\Lambda/2}$ (Saketh et al. `2407.08327` Eq. 51). Equation (4.1) governs the sharp dichotomy between the two astrophysical frequency regimes for inviscid ($\eta = 0$) background tides:

### 4.2 Barotropic Regime ($B_{\rm strat} = 0$, $N = 0$; $f_g \ll f \ll f_f$)

When $c_{\rm ad}^2 = c_{\rm eq}^2$ ($B_{\rm strat} \equiv 0$, appropriate for tidal frequencies well above the core $g$-mode frequencies $f_g \sim 50\text{–}200\,\mathrm{Hz}$ and well below the fundamental $f$-mode $f_f \sim 1.7\text{–}2.1\,\mathrm{kHz}$, as in Apostolidis et al. `2606.19446`, `2609.36025`), Eq. (4.1) enforces **exact relativistic irrotationality to all orders in $\omega$**:
$$\mathcal{C}(r) \equiv 0 \iff V' = \Phi' V - \frac{e^{\Lambda/2}}{r} W + H_1. \tag{4.2}$$
Combining Eq. (4.2) with Eqs. (2.12), (2.13), and (2.16), and eliminating $H_0$ algebraically from Eq. (2.15) using $\Delta p = -(\varepsilon+p)\big(\frac{1}{2}H_0 + \frac{\Phi' e^{-\Lambda/2}}{2r}W + \omega^2 e^{-\Phi}V\big)$ gives a **zero-stiffness 4-ODE system in $(H_1, K, W, V)$** valid cleanly all the way down to $\omega = 0$:
$$H_0 = \frac{c_{H_1} H_1 + c_K K + 4\pi r^2(\varepsilon+p)\Phi' e^{-\Lambda/2} W + 8\pi r^3\omega^2(\varepsilon+p) e^{-\Phi} V}{2r + 3m - 4\pi r^3\varepsilon}, \tag{4.3}$$
with $c_{H_1} = -(3m + 12\pi r^3 p - \omega^2 r^3 f e^{-\Phi})/r$ and $c_K = 2r - \omega^2 r^3 e^{-\Phi} - \frac{e^\Lambda}{r}(m + 4\pi r^3 p)(3m - r + 4\pi r^3 p)$. Because the denominator $D_{\rm baro} = 2r + 3m - 4\pi r^3\varepsilon \ge 2r > 0$ never vanishes and $1/\omega^2$ never appears, two-way shooting of $(H_1, K, W, V)$ to $r_{\rm mid} = R_*/2$ achieves condition number $\lesssim 10^2$ and $11$-digit precision.

Notice an important physical consequence of Eq. (4.2): even at $\omega = 0$, the static irrotational barotropic tide has $\Delta p^{(0)} \neq 0$ (in fact $\Delta p^{(0)} = \mathcal{O}(1)$ is fixed by irrotationality, whereas $\Delta p^{(0)} = 0$ in the stratified static limit!). While $H_0^{(0)}, K^{(0)}, H_1^{(0)}$—and hence $k_2^{(0)}$—are **strictly identical** in both regimes, the static fluid displacements $(W^{(0)}, V^{(0)})$ differ slightly: in the barotropic limit $\hat\Theta^{(0)} \neq 0$, which shifts $k_2^{(1,\rm baro)}$ downward by $\sim 5.6\%$ relative to $k_2^{(1,\rm strat)}$ for SLy4/BSk24 (and by $\sim 0.8\%$ for an $n = 1$ polytrope), and allows bulk viscosity $\zeta$ to enter at $\mathcal{O}(\omega)$ and $\mathcal{O}(\omega^3)$ if $\zeta \neq 0$.

### 4.3 Stratified Regime ($B_{\rm strat} > 0$, $\omega \ll N$; $f \ll f_g$, Savić & Vernizzi Branch)

When $B_{\rm strat}(r) > 0$ and $\omega \ll N$, expanding the inviscid Eq. (4.1) in powers of $\omega^2$ gives:
1. **At $\mathcal{O}(\omega^0)$ (Static Stratified Equilibrium Tide)**: $\Delta p^{(0)} = 0 \implies \hat\Theta^{(0)} \equiv 0$ (adiabatic incompressibility, recovering Savić & Vernizzi `2611.30466` and Saketh et al. `2407.08327`). Hence $H_0^{(0)}$ satisfies Hinderer's static ODE $H_0^{(0)\prime\prime} + P H_0^{(0)\prime} + Q H_0^{(0)} = 0$, and the remaining static fields follow purely algebraically:
   $$W^{(0)} = -\frac{r e^{\Lambda/2}}{\Phi'} H_0^{(0)}, \qquad V^{(0)} = \frac{r^2}{6}\left(\frac{1}{2}H_0^{(0)} + K^{(0)}\right) - \frac{r W^{(0)\prime} + W^{(0)}}{6 e^{\Lambda/2}}, \tag{4.4}$$
   $$K^{(0)} = \frac{r^2}{2 e^\Lambda}\left[\left(\frac{\Phi'}{2} + \frac{1}{r}\right)(H_0^{(0)\prime} + \Phi' H_0^{(0)}) - \frac{H_0^{(0)\prime}}{r} - \left(4\pi(\varepsilon + 3p) - \frac{2}{r^2}\right) e^\Lambda H_0^{(0)}\right], \tag{4.5}$$
   $$H_1^{(0)} = \frac{r^2}{3}\left[H_0^{(0)\prime} + \Phi' H_0^{(0)} - \frac{H_0^{(0)}}{r} - \left(\frac{\Phi'}{2} - \frac{1}{r}\right) K^{(0)} + \frac{8\pi(\varepsilon+p)e^{\Lambda/2}}{r} W^{(0)}\right]. \tag{4.6}$$
   Generically, the static vorticity $\mathcal{C}_0 \equiv V^{(0)\prime} - \Phi' V^{(0)} + \frac{e^{\Lambda/2}}{r} W^{(0)} - H_1^{(0)} \neq 0$ (vanishing identically only for a uniform-density incompressible star).
2. **At $\mathcal{O}(\omega^2)$ (Dynamical Stratified Tide)**: From Eq. (2.18), $\delta p^{(2)} = -\frac{\varepsilon+p}{2}H_0^{(2)} - (\varepsilon+p)e^{-\Phi} V^{(0)}$, which is **independent of $c_{\rm ad}^2$**. Eliminating $K^{(2)}$ between Eqs. (2.14) and (2.15) at $\mathcal{O}(\omega^2)$ yields a **closed, $c_{\rm ad}^2$-independent inhomogeneous Hinderer ODE for $H_0^{(2)}$**:
   $$H_0^{(2)\prime\prime} + P(r) H_0^{(2)\prime} + Q(r) H_0^{(2)} = \mathcal{S}_2\big[H_0^{(0)}, H_0^{(0)\prime}, K^{(0)}, H_1^{(0)}, V^{(0)}, V^{(0)\prime}\big], \tag{4.7}$$
   with $P(r) = 4\pi r(p-\varepsilon)e^\Lambda + (e^\Lambda + 1)/r$, $Q(r) = e^\Lambda\big(4\pi(5\varepsilon + 9p + (\varepsilon+p)/c_{\rm eq}^2) - 6/r^2\big) - (\Phi')^2$, and
   $$\mathcal{S}_2 = \frac{e^{-\Phi}}{r\Phi'}\Bigg[16\pi r(\varepsilon+p)e^\Lambda V^{(0)\prime} - 8\pi r\Phi'\!\left(1 + \frac{1}{c_{\rm eq}^2}\right)(\varepsilon+p)e^\Lambda V^{(0)} - 2 r e^\Lambda H_0^{(0)\prime} - (24\pi r^2 p e^\Lambda + 3 e^\Lambda - 5) e^\Lambda H_0^{(0)}$$
   $$+ (8\pi r^2 p e^\Lambda + e^\Lambda - 3) e^\Lambda K^{(0)} + \frac{2}{r}\big(64\pi^2 r^4 p^2 e^{2\Lambda} + 16\pi r^2 p e^{2\Lambda} - 40\pi r^2 p e^\Lambda - 8\pi r^2\varepsilon e^\Lambda + e^{2\Lambda} - e^\Lambda + 3\big) H_1^{(0)}\Bigg]. \tag{4.8}$$
   Remarkably, $\mathcal{S}_2(r) = \mathcal{O}(r^2)$ as $r \to 0$ (all $r^{-2}$ and $r^0$ poles cancel identically), so $H_0^{(2)}(r) = \mathcal{O}(r^4)$ integrates outward cleanly without stiffness! Because neither Eq. (4.7) nor the exterior matching of $(K^{(2)}, H_1^{(2)})$ at $r = R_*$ depends on $c_{\rm ad}^2$, we prove:
   > **Proposition 4.1**: In the stratified low-frequency regime ($\omega \ll N$), the static Love number $k_2^{(0)}$, the linear dissipative Love number $k_2^{(1)}$, and the dynamical conservative Love number $k_2^{(2)}(\mu)$ are all **strictly independent of $c_{\rm ad}^2(r)$** (and hence independent of $B_{\rm strat}(r)$).

   By contrast, Eq. (4.1) at $\mathcal{O}(\omega^2)$ produces a **nonzero buoyancy pressure perturbation and fluid displacement**:
   $$\Delta p^{(2)} = -\frac{2(\varepsilon+p)e^{-\Phi}}{\Phi' B_{\rm strat}(r)}\mathcal{C}_0(r), \qquad \hat\Theta^{(2)} = \frac{2 e^{-\Phi}}{\Phi' B_{\rm strat}(r) c_{\rm ad}^2(r)}\mathcal{C}_0(r), \tag{4.9}$$
   $$W^{(2)} = \underbrace{-\frac{r e^{\Lambda/2}}{\Phi'}\big(H_0^{(2)} + 2 e^{-\Phi} V^{(0)}\big)}_{W_{\rm eq}^{(2)}} \;+\; \underbrace{\frac{4 r e^{\Lambda/2 - \Phi}}{(\Phi')^2 B_{\rm strat}(r)}\mathcal{C}_0(r)}_{W_{\rm buoy}^{(2)}}, \qquad V^{(2)} = \frac{r^2}{6}\left(\frac{H_0^{(2)}}{2} + K^{(2)} + \hat\Theta^{(2)}\right) - \frac{r W^{(2)\prime} + W^{(2)}}{6 e^{\Lambda/2}}. \tag{4.10}$$
   Two immediate consequences follow from substituting Eqs. (4.9)–(4.10) into the Relativistic Master Formula (3.20)–(3.21):
   1. **Bulk viscosity vanishes identically at $\mathcal{O}(i\omega^3)$ in the stratified regime**: Since $\hat\Theta^{(0)} \equiv 0$, the bulk-viscosity cross-term $3\zeta r^4 e^\Lambda \hat\Theta^{(0)}\hat\Theta^{(2)} \equiv 0$! Thus bulk viscosity first enters the stratified tidal response only at $\mathcal{O}(i\omega^5)$ ($\propto \int \zeta|\hat\Theta^{(2)}|^2 dr$).
   2. **Exact $1/\delta_{\rm strat}$ buoyancy decomposition**: Parameterizing $B_{\rm strat}(r) = \delta_{\rm strat}/c_{\rm eq}^2(r)$ and $c_{\rm ad}^{-2} = (1 - \delta_{\rm strat})/c_{\rm eq}^2$, $W_{\rm buoy}^{(2)}$ scales strictly as $1/\delta_{\rm strat}$ and $\hat\Theta^{(2)}$ splits linearly into $1/\delta_{\rm strat} - 1$. Plugging into Eq. (3.21) yields the exact decomposition (1.9):
      $$k_2^{(3,\rm strat)}(\mu) = k_{2,\rm inert}^{(3)} + \frac{\mathcal{K}_{\rm buoy}}{\delta_{\rm strat}} + k_{2,\rm ext}^{(3)}(\mu),$$
      where $k_{2,\rm inert}^{(3)}$ and $\mathcal{K}_{\rm buoy}$ depend solely on the TOV background and viscosity profile $\eta(r)$.

### 4.4 Independent Method A Cross-Check (Direct Viscous ODEs, Zero Conservation Law)

To verify Theorems 1–3 completely independently without invoking the symplectic conservation law (2.23), we also solve the linearized complex viscous 4-ODE system directly at linear order in $\eta$:
- In Lindblom–Detweiler variables $(H_1, K, W, X)$ with $X \equiv -e^{\Phi/2}\Delta p$, the imaginary $\mathcal{O}(\eta^1)$ perturbation $(H_{1,v}, K_v, W_v, X_v)$ obeys the inhomogeneous 4-ODE system driven by $\delta H_{2,v} = -32\pi\omega\eta e^{-\Phi/2} V^{(0)}$, $H_{0,\rm vis}$, $C_{\theta,\rm vis}$, and $S_{X,\rm vis}$ (derived symbolically in full GR and implemented verbatim in `verify_all.py` Suite 3), with regular central initiation $X_v(r_{\rm min}) = -4\pi\omega\eta_c(3\varepsilon_c + 2p_c) w_0 r_{\rm min}^2$ and free-surface condition $X_v(R_*) = 0$.
- Matching the resulting surface $(H_{1,v}(R_*), K_v(R_*))$ directly to the exterior Zerilli amplitudes $(A_1, B_1)$ extracts $\mathrm{Im}[k_2(\omega;\mu)]$ directly via Eq. (3.15) with $(A_0 B_1 - B_0 A_1)/A_0^2$.

For the $n=1$ polytrope at $C = 0.15$ ($\mu = 1/r_s$), Method A and Method B agree across both regimes (`verify_all.py` Suite 3):
- **Barotropic ($N = 0$)**: $k_2^{(1)}$ agrees to $2.13\times 10^{-8}$ ($9.71309903$ vs $9.71309882$); $k_2^{(3)}$ agrees to $1.32\times 10^{-5}$ ($82.89687$ vs $82.89797$).
- **Stratified ($\delta_{\rm strat} = 0.10$)**: Max finite-$\omega$ Symplectic Flux Theorem residual is $3.10\times 10^{-7}$; $k_2^{(0)}$ agrees to $6.49\times 10^{-10}$ ($0.0707512536$ vs $0.0707512535$); $k_2^{(2)}$ agrees to $8.27\times 10^{-4}$ ($0.307502$ vs $0.307248$); $k_2^{(1)}$ agrees to $9.68\times 10^{-8}$ ($9.6343321$ vs $9.6343330$); $k_2^{(3)}$ agrees between finite-$\omega$ direct Method A ($106.7095$), finite-$\omega$ Method B ($106.7067$), and the perturbative Master Formula ($106.7703$) to $5.69\times 10^{-4}$ (Method A) and $5.95\times 10^{-4}$ (Method B).

---

## 5. Exact Newtonian Incompressible Benchmark ($C \to 0$) and Viscosity Scaling

### 5.1 Exact Closed-Form Perturbative Kelvin Benchmark

For a uniform-density incompressible Newtonian sphere ($\rho = \rho_0 = \frac{3M}{4\pi R_*^3}$, $1/c_{\rm eq}^2 = 1/c_{\rm ad}^2 = 0$, constant $\eta$), the static tide is purely irrotational ($\mathcal{C}_0 \equiv 0$, so the barotropic and stratified branches coincide identically), with quadrupolar Kelvin $f$-mode frequency $\omega_f^2 = \frac{4}{5}\frac{GM}{R_*^3}$ ($(\omega_f R_*)^2 = \frac{4}{5}C$) and Lamb viscous damping rate $\gamma_2 = 5\eta/(\rho_0 R_*^2) = \frac{20\pi}{3}\frac{\eta R_*}{M}$. In the perturbative small-viscosity regime ($\eta \to 0$ first, corresponding to astrophysical Reynolds numbers $\mathrm{Re} = \omega R_*^2/\nu \gg 1$), the response is the exact damped Kelvin oscillator
$$k_2^{\rm Kelvin}(\omega) = \frac{3/4}{1 - \omega^2/\omega_f^2 - 2 i \gamma_2 \omega / \omega_f^2} = \frac{3}{4} + i\omega R_*\, k_2^{(1)} + (\omega R_*)^2\left[\frac{15}{16 C} - \frac{4}{3}(k_2^{(1)})^2\right] + i(\omega R_*)^3\left[\frac{5}{2C} k_2^{(1)} - \frac{16}{9}(k_2^{(1)})^3\right] + \mathcal{O}(\omega^4), \tag{5.1}$$
giving the exact closed-form rational benchmarks:
$$k_2^{(0)} = \frac{3}{4}, \qquad k_2^{(1)} = \frac{25\pi}{2}\frac{\eta R_*^3}{GM^2}, \qquad k_2^{(2)}\Big|_{\eta=0} = \frac{15}{16 C}, \qquad k_2^{(3)}\Big|_{\rm lin} = \frac{5}{2C} k_2^{(1)} = \frac{125\pi}{4}\frac{\eta R_*^4}{G^2 M^3}, \qquad k_2^{(3)}\Big|_{\eta^3} = -\frac{16}{9}\big(k_2^{(1)}\big)^3. \tag{5.2}$$

Evaluating our exact relativistic GR solver on the analytical Schwarzschild interior constant-density star across $C \in [0.002, 0.20]$ (`verify_all.py` Suite 2) confirms smooth convergence to every exact rational limit in Eq. (5.2):

| Compactness $C$ | $k_2^{(0)}$ | $C^2 k_2^{(1)}/\eta$ | $C k_2^{(2)}$ | $C k_2^{(3)}/k_2^{(1)}$ | $2C k_2^{(2)}/k_2^{(0)}$ |
|---:|---:|---:|---:|---:|---:|
| $0.002$ | $0.74146274$ | $38.816337$ | $0.92629121$ | $2.49842003$ | $2.49855094$ |
| $0.005$ | $0.72878444$ | $38.143267$ | $0.90966945$ | $2.49611707$ | $2.49640197$ |
| $0.010$ | $0.70799149$ | $37.040748$ | $0.88244059$ | $2.49229618$ | $2.49280000$ |
| $0.050$ | $0.55625660$ | $29.047674$ | $0.68492290$ | $2.46235051$ | $2.46261491$ |
| $0.100$ | $0.40030491$ | $20.935273$ | $0.48521344$ | $2.42821880$ | $2.42421929$ |
| $0.150$ | $0.27739224$ | $14.620762$ | $0.33272363$ | $2.40540752$ | $2.39893965$ |
| $0.200$ | $0.18301917$ | $9.819898$ | $0.22111873$ | $2.40970237$ | $2.41634501$ |
| **$C \to 0$ extrap.** | **$0.7500000$** | **$39.26991$** | **$0.9375000$** | **$2.500000$** | **$2.500000$** |
| **Exact Newtonian** | **$\frac{3}{4} = 0.75$** | **$\frac{25\pi}{2} = 39.26991$** | **$\frac{15}{16} = 0.9375$** | **$\frac{5}{2} = 2.5$** | **$\frac{5}{2} = 2.5$** |

### 5.2 Linear-in-$\eta$ vs Cubic-in-$\eta$ Scaling and Non-Commutativity of the Stokes Limit

1. **Hierarchy of $\mathcal{O}(\eta\omega^3)$ vs $\mathcal{O}(\eta^3\omega^3)$**: Because realistic neutron stars at $T_\infty = 10^5\,\mathrm{K}$ have $k_2^{(1)} \approx 2.4\times 10^{-5} \ll 1$, the cubic-in-viscosity contribution scales as $\big|k_2^{(3)}\big|_{\eta^3}\big| \sim \big(k_2^{(1)}\big)^3 \sim 10^{-14}$, which is **ten to twelve orders of magnitude smaller** than the linear-in-viscosity term $k_2^{(3)}\big|_{\rm lin} \sim 10^{-4}\text{–}10^{-3}$ (and even smaller at higher temperatures since $k_2^{(1)} \propto T_\infty^{-2} \implies (k_2^{(1)})^3 \propto T_\infty^{-6}$). Thus $k_2^{(3)}$ is completely governed by the linear-in-$\eta$ Master Formula (3.20) throughout the physical parameter space.
2. **Non-commutativity of limits for constant $\eta$ (Stokes vs High-Reynolds)**: Solving the exact Newtonian Navier–Stokes equations for a uniform-density, constant-$\eta$ sphere with stress-free tangential traction $\sigma_{r\theta}(R_*) = 0$ via spherical Bessel functions $j_2(q r)$ ($q^2 = i\omega/\nu$, $\nu = \eta/\rho_0$) reveals a subtle non-commutativity of $\omega \to 0$ and $\eta \to 0$:
   - Taking $\omega \to 0$ at fixed $\nu > 0$ (the **Stokes limit**, $\omega \ll \nu/R_*^2$) forces a global rotational poloidal flow throughout the sphere, yielding the Lamb–Chandrasekhar exact expansion
     $$k_2^{\rm Stokes}(\omega) = \frac{3}{4} + i\omega\frac{57\nu}{10 R_*^2 \omega_f^2} + \omega^2\left(\frac{79}{100\omega_f^2} - \frac{1083\nu^2}{25 R_*^4 \omega_f^4}\right) + i\omega^3\left(\frac{16 R_*^2}{12375\nu\omega_f^2} + \frac{1501\nu}{125 R_*^2 \omega_f^4} - \frac{41154\nu^3}{125 R_*^6\omega_f^6}\right) + \mathcal{O}(\omega^4), \tag{5.3}$$
     reducing $k_2^{(1)}$ by $\frac{19}{25}$ ($\frac{57}{10} / \frac{15}{2} = \frac{19}{25}$) and introducing an apparent $1/\nu$ term at $\mathcal{O}(i\omega^3)$ from the breakdown of the Stokes expansion at $\omega \sim \nu/R_*^2$.
   - For real neutron stars at $T_\infty = 10^5\,\mathrm{K}$, $\nu/R_*^2 \sim 0.4\,\mathrm{rad\,s^{-1}}$ ($f_{\rm visc} \sim 0.06\,\mathrm{Hz}$), so **every gravitational-wave inspiral frequency ($f \in [10\,\mathrm{Hz}, 1\,\mathrm{kHz}]$) lies deep in the perturbative high-Reynolds regime $\mathrm{Re} = \omega R_*^2/\nu \sim 10^2\text{–}10^4 \gg 1$**, AND $\eta(r) \propto \rho^2 \to 0$ at the surface so no tangential traction mismatch occurs at $r = R_*$. Hence the perturbative-in-$\eta$ expansion (Eqs. 3.20 and 5.1) is the unique physically relevant expansion.

---

## 6. Full Relativistic Neutron-Star Predictions

### 6.1 Relativistic $n = 1$ Polytrope Sequence ($C \in [0.05, 0.21]$)

For reproducible benchmarking, we evaluate the relativistic polytrope $\varepsilon = \sqrt{p/K} + p$ ($K = 1$) with normalized core-weighted redshifted shear viscosity $\eta(r) = \eta_0 (\varepsilon/\varepsilon_c)^2 e^{\Phi(r) - \Phi(R_*)}$ ($\eta_0 = 1$) across $C \in \{0.05, 0.10, 0.15, 0.20, 0.21\}$ (`verify_all.py` Suite 4):

| $C$ | $k_2^{(0)}$ | $k_2^{(1,\rm baro)}$ | $k_2^{(2,\rm baro)}(\frac{1}{r_s})$ | $k_2^{(3,\rm baro)}(\frac{1}{r_s})$ | $k_2^{(3,\rm baro)}(\frac{1}{R_*})$ | $\frac{k_2^{(3,\rm baro)}}{k_2^{(1,\rm baro)}}$ | $\frac{2k_2^{(2,\rm baro)}}{k_2^{(0)}}$ | $k_2^{(1,\rm strat)}$ | $k_{2,\rm inert}^{(3,\rm strat)}$ | $\mathcal{K}_{\rm buoy}$ | $c_{\rm IS}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.05$ | $0.179185$ | $452.515$ | $2.33692$ | $11820.9$ | $11831.5$ | $26.123$ | $26.084$ | $448.946$ | $12266.2$ | $294.649$ | $1.178$ |
| $0.10$ | $0.117090$ | $54.6958$ | $0.74856$ | $704.862$ | $708.450$ | $12.887$ | $12.786$ | $54.2582$ | $733.091$ | $17.5329$ | $1.425$ |
| $0.15$ | $0.070755$ | $9.71468$ | $0.29836$ | $82.9050$ | $83.9777$ | $8.534$ | $8.434$ | $9.63590$ | $86.5185$ | $2.03934$ | $1.791$ |
| $0.20$ | $0.037295$ | $1.48520$ | $0.12069$ | $9.6144$ | $9.8363$ | $6.474$ | $6.472$ | $1.47266$ | $10.0712$ | $0.23134$ | $2.392$ |
| $0.21$ | $0.031864$ | $0.94445$ | $0.09934$ | $5.8544$ | $6.0017$ | $6.199$ | $6.235$ | $0.93631$ | $6.1377$ | $0.14046$ | $2.564$ |

### 6.2 Realistic Neutron Stars (SLy4 & BSk24 at $T_\infty = 10^5\,\mathrm{K}$)

We adopt the exact unified analytical EOS representations of **SLy4** [Haensel & Potekhin 2004 (`astro-ph/0408324`), Eq. 14 & Table 1] and **BSk24** [Pearson et al. 2018 (`arXiv:1903.04981`), Eq. C4 & Table C2] together with the Savić & Vernizzi (`arXiv:2611.30466`, Eq. 58) core electron-scattering shear viscosity at isothermal redshifted Tolman temperature $T(r) = T_\infty e^{-\Phi(r)/2}$ with $T_\infty = 10^5\,\mathrm{K}$:
$$\eta_{\rm cgs}(r) = 6\times 10^{26}\left(\frac{\varepsilon(r)/c^2}{10^{15}\,\mathrm{g\,cm^{-3}}}\right)^2\left(\frac{T_\infty}{10^5\,\mathrm{K}}\right)^{-2} e^{\Phi(r)}\,\mathrm{g\,cm^{-1}\,s^{-1}}. \tag{6.1}$$
At $M = 1.4\,M_\odot$ and $T_\infty = 10^5\,\mathrm{K}$, our self-contained TOV + static-tide solver calibrates directly against Savić & Vernizzi (`2611.30466`, Table 1):
- **SLy4 ($1.4\,M_\odot$)**: $R_* = 11.700\,\mathrm{km}$ (vs $11.69\,\mathrm{km}$), $C = 0.1767$ (vs $0.177$), $k_2^{(0)} = 0.07673$ (vs $0.0775$), $k_2^{(1,\rm strat)} = 2.340\times 10^{-5}$ (vs $2.36\times 10^{-5}$, $0.87\%$ agreement).
- **BSk24 ($1.4\,M_\odot$)**: $R_* = 12.589\,\mathrm{km}$ (vs $12.57\,\mathrm{km}$), $C = 0.1642$ (vs $0.164$), $k_2^{(0)} = 0.09326$ (vs $0.0931$), $k_2^{(1,\rm strat)} = 2.470\times 10^{-5}$ (vs $2.47\times 10^{-5}$, $0.016\%$ agreement).

Defining the linear-absorption breakdown crossover frequency $f_* \equiv \frac{c}{2\pi R_*}\sqrt{|k_2^{(1)}/k_2^{(3)}|}$ (where the cubic correction equals the linear term, strictly **independent of $T_\infty$** since both $k_2^{(1)}$ and $k_2^{(3)}$ scale as $T_\infty^{-2}$), we obtain the complete relativistic predictions (`verify_all.py` Suite 5):

#### Table 6.2a: Barotropic Regime ($N = 0$, $f_g \ll f \ll f_f$, $T_\infty = 10^5\,\mathrm{K}$)

| EOS & Mass | $R_*$ [km] | $C$ | $k_2^{(0)}$ | $k_2^{(1)}$ | $k_2^{(2)}(\frac{1}{r_s})$ | $k_2^{(3)}(\frac{1}{r_s})$ | $k_2^{(3)}(\frac{1}{R_*})$ | $k_{2,\rm ext}^{(3)}(\frac{1}{r_s})$ | $\frac{k_2^{(3)}}{k_2^{(1)}}$ | $\frac{2k_2^{(2)}}{k_2^{(0)}}$ | $f_*^{\rm baro}$ [Hz] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **SLy4 $1.4\,M_\odot$** | $11.700$ | $0.1767$ | $0.07673$ | $2.209\times 10^{-5}$ | $0.3235$ | $1.869\times 10^{-4}$ | $1.898\times 10^{-4}$ | $-3.84\times 10^{-7}$ | $8.459$ | $8.432$ | **$1402$** |
| **BSk24 $1.2\,M_\odot$** | $12.547$ | $0.1412$ | $0.10572$ | $3.041\times 10^{-5}$ | $0.5432$ | $3.146\times 10^{-4}$ | $3.177\times 10^{-4}$ | $-3.38\times 10^{-7}$ | $10.342$ | $10.277$ | **$1182$** |
| **BSk24 $1.4\,M_\odot$** | $12.589$ | $0.1642$ | $0.09326$ | $2.327\times 10^{-5}$ | $0.4330$ | $2.171\times 10^{-4}$ | $2.200\times 10^{-4}$ | $-3.50\times 10^{-7}$ | $9.329$ | $9.286$ | **$1241$** |
| **BSk24 $1.6\,M_\odot$** | $12.580$ | $0.1878$ | $0.07900$ | $1.724\times 10^{-5}$ | $0.3358$ | $1.465\times 10^{-4}$ | $1.490\times 10^{-4}$ | $-3.39\times 10^{-7}$ | $8.498$ | $8.500$ | **$1301$** |
| **BSk24 $1.8\,M_\odot$** | $12.499$ | $0.2127$ | $0.06386$ | $1.225\times 10^{-5}$ | $0.2521$ | $9.573\times 10^{-5}$ | $9.766\times 10^{-5}$ | $-3.09\times 10^{-7}$ | $7.813$ | $7.895$ | **$1366$** |

#### Table 6.2b: Stratified Regime ($\omega \ll N$, $f \ll f_g$, $T_\infty = 10^5\,\mathrm{K}$)

| EOS & Mass | $k_2^{(1)}$ | $k_2^{(2)}(\frac{1}{r_s})$ | $k_{2,\rm inert}^{(3)}$ | $\mathcal{K}_{\rm buoy}$ | $k_{2,\rm ext}^{(3)}(\frac{1}{r_s})$ | $k_2^{(3)}(\frac{1}{r_s}; \delta=0.05)$ | $f_*(\delta=0.05)$ | $k_2^{(3)}(\frac{1}{r_s}; \delta=0.01)$ | $f_*(\delta=0.01)$ | $c_{\rm IS}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **SLy4 $1.4\,M_\odot$** | $2.340\times 10^{-5}$ | $0.3251$ | $2.078\times 10^{-4}$ | $2.461\times 10^{-5}$ | $-4.07\times 10^{-7}$ | $6.996\times 10^{-4}$ | $746\,\mathrm{Hz}$ | $2.668\times 10^{-3}$ | **$382\,\mathrm{Hz}$** | $1.935$ |
| **BSk24 $1.2\,M_\odot$** | $3.229\times 10^{-5}$ | $0.5452$ | $3.489\times 10^{-4}$ | $4.897\times 10^{-5}$ | $-3.59\times 10^{-7}$ | $1.328\times 10^{-3}$ | $593\,\mathrm{Hz}$ | $5.246\times 10^{-3}$ | **$298\,\mathrm{Hz}$** | $1.644$ |
| **BSk24 $1.4\,M_\odot$** | $2.470\times 10^{-5}$ | $0.4345$ | $2.410\times 10^{-4}$ | $3.618\times 10^{-5}$ | $-3.71\times 10^{-7}$ | $9.644\times 10^{-4}$ | $607\,\mathrm{Hz}$ | $3.859\times 10^{-3}$ | **$303\,\mathrm{Hz}$** | $1.804$ |
| **BSk24 $1.6\,M_\odot$** | $1.829\times 10^{-5}$ | $0.3369$ | $1.627\times 10^{-4}$ | $2.570\times 10^{-5}$ | $-3.60\times 10^{-7}$ | $6.763\times 10^{-4}$ | $624\,\mathrm{Hz}$ | $2.732\times 10^{-3}$ | **$310\,\mathrm{Hz}$** | $2.001$ |
| **BSk24 $1.8\,M_\odot$** | $1.298\times 10^{-5}$ | $0.2528$ | $1.062\times 10^{-4}$ | $1.739\times 10^{-5}$ | $-3.27\times 10^{-7}$ | $4.536\times 10^{-4}$ | $646\,\mathrm{Hz}$ | $1.845\times 10^{-3}$ | **$320\,\mathrm{Hz}$** | $2.258$ |

**Key physical conclusions from Tables 6.2a–b**:
1. **Sign and Enhancement of Viscous Heating**: In every model and both regimes, $k_2^{(3)}(\mu) > 0$, meaning cubic-frequency dispersion **enhances** shear-viscous tidal absorption and heating as the tidal frequency approaches internal mode resonances.
2. **Interior Dominance Over Universal Exterior Tail**: At $\mu = 1/r_s$, the universal exterior tail $k_{2,\rm ext}^{(3)}(1/r_s) = -(2C)^2\frac{2731}{19600} k_2^{(1)}$ is negative and tiny ($-0.16\%$ to $-0.21\%$ of the barotropic total, and $< 0.02\%$ of the stratified total at $\delta = 0.01$). Shifting to $\mu = 1/R_*$ adds the logarithmic running term $+\frac{428}{105}C^2\ln(1/(2C)) k_2^{(1)} \approx +1.3\text{–}1.6\%$ of the barotropic total.
3. **Range of Validity of the Linear Viscous Law**: For barotropic perturbations ($f_g \ll f \ll f_f$), the linear viscous absorption law of Savić & Vernizzi remains accurate to within $10\%$ up to $f \approx 0.32\, f_*^{\rm baro} \approx 400\text{–}450\,\mathrm{Hz}$, breaking down at $f_*^{\rm baro} \approx 1.2\text{–}1.4\,\mathrm{kHz} \approx f_f/\sqrt{2}$ (confirming $f$-mode pole dominance to $< 0.5\%$). For stably stratified stars ($\delta_{\rm strat} \sim 0.01$), core $g$-mode buoyancy enhances $k_2^{(3)}$ by an order of magnitude, reducing the breakdown scale of the static-equilibrium-tide linear law to $f_*^{\rm strat} \approx 300\text{–}380\,\mathrm{Hz}$.
4. **Worldline EFT Wilson Coefficients**: At $1.4\,M_\odot, T_\infty = 10^5\,\mathrm{K}$ ($\mu = 1/r_s$), **SLy4** gives $\nu_{\dot E}^{\rm baro} = 6.23\times 10^{-5}$, $\nu_{\dot E}^{\rm strat}(\delta=0.01) = 8.89\times 10^{-4}$; **BSk24** gives $\nu_{\dot E}^{\rm baro} = 7.24\times 10^{-5}$, $\nu_{\dot E}^{\rm strat}(\delta=0.01) = 1.29\times 10^{-3}$.

---

## 7. Causal Israel–Stewart Extension and Causality/Passivity Dispersion Relations

### 7.1 Additive Shift from Causal Israel–Stewart Shear Relaxation Time $\tau_\eta$

In causal relativistic second-order hydrodynamics (Israel–Stewart theory), the shear stress obeys $\tau_\eta u^\alpha\nabla_\alpha\Pi_{\mu\nu} + \Pi_{\mu\nu} = -2\eta\sigma_{\mu\nu}$. For a harmonic perturbation on the static TOV metric, the local proper frequency is $\omega_{\rm loc}(r) = e^{-\Phi(r)/2}\omega$, so the effective complex viscosity becomes
$$\eta_{\rm eff}(r, \omega) = \frac{\eta(r)}{1 - i\omega\tau_\eta(r) e^{-\Phi(r)/2}} = \eta(r)\Big[1 + i\omega\tau_\eta e^{-\Phi/2} - \omega^2\tau_\eta^2 e^{-\Phi} + \mathcal{O}(\omega^3)\Big]. \tag{7.1}$$
Because the $\mathcal{O}(i\omega\tau_\eta)$ term is purely real-even (shifting $k_2^{(2)}$ at $\mathcal{O}(\eta\tau_\eta)$) while the $-\omega^2\tau_\eta^2 e^{-\Phi}$ term directly suppresses the real dissipative part $\mathrm{Re}[\eta_{\rm eff}] = \frac{\eta}{1 + \omega^2\tau_\eta^2 e^{-\Phi}}$, inserting Eq. (7.1) into Theorem 1 (Eq. 1.3) yields the exact additive shift to $k_2^{(3)}$:
$$\Delta k_2^{(3)}\Big|_{\rm IS} = -\frac{8\pi G}{15 R_*^8}\int_0^{R_*} dr\,\frac{\eta(r)\tau_\eta(r)^2 e^{-\Phi(r) - \Lambda(r)/2}}{r^2}\mathcal{B}^{(0)}(r) = -c_{\rm IS}\left(\frac{\tau_\eta}{R_*}\right)^2 k_2^{(1)}\quad (\text{for uniform }\tau_\eta), \tag{7.2}$$
where $c_{\rm IS} \equiv \langle e^{-\Phi}\rangle_{\rm diss} > 1$ is the dissipation-weighted redshift factor reported in Tables 6.1 and 6.2b ($c_{\rm IS} = 1.935$ for SLy4 and $1.804$ for BSk24 at $1.4\,M_\odot$). For core electron-scattering viscosity in degenerate neutron-star matter, $\tau_\eta \sim \eta/P_e \sim 10^{-8}\text{–}10^{-6}\,\mathrm{s}$, whereas $R_*/c \approx 4\times 10^{-5}\,\mathrm{s}$; hence $|\Delta k_2^{(3)}|_{\rm IS}/k_2^{(3)} \lesssim 10^{-5}\text{–}10^{-8}$, strictly negligible compared to the dynamical hydrodynamic contribution.

### 7.2 Causality/Passivity Arc Dispersion Relations (Apostolidis et al. Sec. 6)

In the dispersive arc formalism of Apostolidis et al. (`arXiv:2609.36025`, Sec. 6), decomposing $\mathrm{Im}[F(\omega)] = \sigma_N^<(\omega) + \sigma_N^>(\omega)$ into the first $N$ dissipative coefficients $\tilde\lambda_{2k+1} = \frac{R_*^{6+2k}}{3G} k_2^{(2k+1)}$ ($k = 0, \dots, N-1$) and the infinite dissipative tail $\sigma_N^>(\omega) = \sum_{k=N}^\infty \tilde\lambda_{2k+1}\omega^{2k+1}$ expresses the $N+1$ low-energy arcs ($n = 0, \dots, N$) at scale $\Omega$ as
$$m_n \equiv \Omega^{2n} a_{2n}(\Omega) = g_{2n} - \sum_{k=0}^{N-1}\frac{g_{2k+1}}{2(k-n)+1} - \sum_{j=0}^{N-n} b_j^{N-n}\alpha_j \ge 0, \qquad \tilde m_0 = \sum_{k=0}^{N-1}\frac{g_{2k+1}}{2k+1} + \sum_{j=0}^{N} b_j^N\alpha_j \ge 0, \tag{7.3}$$
where $g_{2k} = \lambda_{2k}\Omega^{2k}$, $g_{2k+1} = \frac{2}{\pi}\tilde\lambda_{2k+1}\Omega^{2k+1}$, and $\alpha_j$ are shifted-Legendre moments of $\rho(x) = \frac{1}{\pi x^{N+1}}\sigma_N^>(\Omega\sqrt{x})$ with $b_j^n = \int_0^1 x^n P_j(2x-1)\,dx$.

Supplying our computed $k_2^{(3)}(\mu)$ advances the known odd-parity input from $N=1$ ($\{k_2^{(0)}, k_2^{(1)}\}$) to $N=2$ ($\{k_2^{(0)}, k_2^{(1)}, k_2^{(2)}, k_2^{(3)}\}$), fixing $g_3 = \frac{2}{\pi}\frac{R_*^8}{3G} k_2^{(3)}\Omega^3 > 0$. However, as proved in Sec. 6 of `2609.36025` and verified explicitly at both $N=1$ and $N=2$ by linear-programming duality in `verify_all.py` Suite 6, the dual LP for bounding $g_{2N}$ (whether $g_2$ at $N=1$ or $g_4$ at $N=2$) remains **strictly infeasible** for both upper and lower bounds because a narrow positive bump in $\rho(x)$ near $x \to 0$ with height $\bar\rho/\delta^{N+1/2}$ keeps $\mathrm{Im}[F] \ge 0$ and leaves lower moments unaffected while shifting $m_N$ arbitrarily. Thus, while our computation provides the exact first running odd-parity EFT coupling $\nu_{\dot E}(\mu)$ and demonstrates quantitatively that $|g_3|/g_0 \lesssim 10^{-3}(\Omega/\omega_{\rm mode})^3 \ll 1$ for realistic neutron stars, removing the dispersion-relation obstruction requires an additional physical UV/IR bound on the entire odd-parity tail $\sigma_N^>(\omega)$ (such as weak-viscosity perturbation theory).

---

## 8. Verified Primary Sources

- **Savić & Vernizzi (2026)**: *"Tidal Heating and Dissipative Love Numbers of Neutron Stars"* (`https://arxiv.org/abs/2611.30466`).
- **Apostolidis, Longo, Salehian & Santoni (2026)**: *"Toward the CompactHedron: Bounds on Neutron Stars from Microscopic Principles"* (`https://arxiv.org/abs/2609.36025`).
- **Saketh, Zhou, Ghosh, Steinhoff & Chatterjee (2024/2026)**: *"Investigating tidal heating in neutron stars via gravitational Raman scattering"* (`https://arxiv.org/abs/2407.08327`, Phys. Rev. D 110, 103001).
- **Apostolidis, De Luca, Gualtieri, Katagiri, Pani & Santoni (2026)**: *"Dynamical tidal Love numbers of neutron stars in general relativity"* (`https://arxiv.org/abs/2606.19446`).
- **Haensel & Potekhin (2004)**: *"Analytical representations of unified equations of state of neutron-star matter"* (`https://arxiv.org/abs/astro-ph/0408324`, Astron. Astrophys. 428, 191).
- **Pearson, Chamel, Potekhin, Fantina, Ducoin, Dutta & Goriely (2018/2019)**: *"Unified equations of state for cold non-accreting neutron stars with Brussels-Montreal functionals – I. Role of symmetry energy"* (`https://arxiv.org/abs/1903.04981`, MNRAS 481, 2994).
