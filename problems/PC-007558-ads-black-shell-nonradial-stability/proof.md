# PC-7558 · Frozen three-component polar modes of a finite-curvature AdS black shell

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7558) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12471#issuecomment-8180521769) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/91eab12553a99d92b31e75b5d7ac41521ead59f0/problems/PC-007558-ads-black-shell-nonradial-stability)

## Scope and matter model

I use a nonrotating shell at $R=9M/4$ with the Israel surface stress and the specific equilibrium decomposition below as a **model assumption** at finite $kR$. The calculation tests the isotropic polar sector. There is no intercomponent exchange, shear or bulk viscosity. Formulas with exchange in the earlier version are outside this claim.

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
which identically satisfy the normal Gauss constraint:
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
with the following choice of values $\rho_{g0} = \frac{kR + (kR-1)s_-}{12\pi k R^2 s_-} \to \frac{1}{12\pi R}$, $\rho_{s0} = \frac{1}{16\pi k R^2} = O(1/kR)$, and $\rho_{\tau 0} = \sigma_0 - \rho_{g0} - \rho_{s0} = \frac{k}{4\pi} - \frac{1}{6\pi R} + O(1/kR^2)$.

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
- **Exterior outgoing/decaying boundary condition:** For $\operatorname{Im}\omega > 0$, the unique outgoing exterior solution decays exponentially as $\Psi_+ \sim e^{i\omega r_*} \to 0$ as $r_* \to +\infty$, and its logarithmic derivative $L_+(\omega) \equiv f_+(R)\Psi'_+(R)/\Psi_+(R)$ is **holomorphic throughout the open UHP $\operatorname{Im}\omega > 0$**.

### 2.2 Perturbed First and Second Fundamental Forms, Conservation Laws, and Covariant Shear

In the **polar sector**, perturbing the induced metric $\gamma_{ab}$ and Israel tensor $I^a{}_b$ on each side $\pm$ with displacement $\delta r_\pm$ yields:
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
- **Exact linearized shell conservation laws:** Eliminating $(K_+, H_{1,+})$ via Eq. (2.5) and keeping $(K_-, H_{1,-}, \delta r_+, \delta r_-)$ completely arbitrary, the conservation equations take the form:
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
- **Exact 3D covariant viscoelastic shear tensor:** Computing $\sigma_{ab} \equiv \frac{1}{2}(D_a u_b + D_b u_a + u_a a_b + u_b a_a) - \frac{1}{2}\theta_{\mathrm{exp}}(\gamma_{ab} + u_a u_b)$ on the perturbed 3-metric $\gamma_{ab}$ gives:
  $$
  \sigma_{\theta\phi}^{\mathrm{ax}} = -\frac{1}{2} v_{\mathrm{ax}}\sin\theta\,(Y''_\ell - \cot\theta\,Y'_\ell) \quad (\text{$h_0$ cancels identically!}),
  \qquad
  \sigma_{\theta\theta}^{\mathrm{pol}} - \frac{\sigma_{\phi\phi}^{\mathrm{pol}}}{\sin^2\theta} = v_{\mathrm{pol}}\,(Y''_\ell - \cot\theta\,Y'_\ell).
  \tag{2.9}
  $$
  Thus a standard covariant Kelvin–Voigt viscoelastic shear stress $\delta S_{ab}^{\mathrm{visco}} = -2\!\left(\eta + \frac{i s_+\mu}{\omega}\right)\sigma_{ab}$ (with shear viscosity $\eta \ge 0$ and shear modulus $\mu \ge 0$) yields identically $\Pi_{\mathrm{pol}} = -\frac{1}{R^2}\!\left(\eta + \frac{i s_+\mu}{\omega}\right) v_{\mathrm{pol}}$ in the polar sector and $\Pi_{\mathrm{ax}} = -\frac{1}{R^2}\!\left(\eta + \frac{i s_+\mu}{\omega}\right) v_{\mathrm{ax}}$ in the axial sector.


## Frozen composition and a check independent of the constitutive row

For a mode $e^{-i\omega t}$ the stiff component shares the velocity of the gas and separately conserves energy. Thus $i\omega\delta\rho_s/s_+=2\rho_{s0}\theta_{\rm exp}$, whereas the total has $\sigma_0+p_0$ in place of $2\rho_{s0}$. The brane perturbation vanishes. For $\omega\ne0$, gas pressure $\rho_g/2$ and stiff pressure $\rho_s$ now give
$$
 \delta p=\tfrac12(\delta\sigma+\delta\rho_s)
 =\left(\tfrac12+\frac{\rho_{s0}}{\sigma_0+p_0}\right)\delta\sigma
 =\left(\tfrac12+\frac{1}{2kR(1+1/s_-)}\right)\delta\sigma .
$$
Here $8\pi R(\sigma_0+p_0)=1+1/s_-$. This is the compressional branch obtained as frequency tends to zero. Static composition perturbations need separate treatment. The reduction presumes the stated decomposition, so in particular its high-curvature limit cannot simply be used at finite curvature.

In the determinant code the unknowns multiply the exterior and regular interior master solutions and a proper displacement. The first two rows enforce continuity of the angular and time metric perturbations. The last imposes the pressure relation on the Israel variations. Two versions of this row use (i) the stiff density computed directly from expansion and surface momentum, with both exchange parameters zero, and (ii) the effective coefficient just derived. The reduction uses the first two matching equations, so equality of roots is the relevant check. The third comparison sets $\delta p=\delta\sigma/2$ by hand, appropriate to gas with frozen tension and no stiff perturbation.

## Revised finite-curvature roots

For $M=1$, evaluate the determinant at $\omega=i\epsilon$ for $\epsilon=10^{-4},10^{-5},10^{-6}$, doubling the exterior base mesh 260, 520, 1040 with Richardson extrapolation. Solve for a sign-changing zero in $k^2\in[0.03,0.25]$. The broad search bracket is numerical and does not require positivity of every component throughout it.

| Angular degree | Frozen three-component | Comparison coefficient 1/2 |
|---:|---:|---:|
| 2 | 0.058050 | 0.188562 |
| 3 | 0.070344 | 0.101801 |
| 4 | 0.077025 | 0.092224 |
| 6 | 0.084654 | 0.090869 |
| 10 | 0.091769 | 0.093949 |
| 20 | 0.097905 | 0.098452 |
| 41 | 0.101376 | 0.101507 |

These are numerical near-static roots on the finest grid. They do not count other unstable frequencies or establish either side of a global stability boundary. In particular the old quadrupole window above the pressure sign change is withdrawn. At $k^2M^2=0.057$ the code additionally checks positive component densities and finds a growing quadrupole with $M\operatorname{Im}\omega\simeq0.02100$ on the imaginary axis with two exterior solvers. Logarithmic derivatives can introduce poles in general. On this positive imaginary axis the regular interior and decaying exterior solutions of the master equations with positive potential have no radial nodes, by integration of the positive energy identity between a putative node and the respective endpoint. The numerical example indicates instability of this finite-curvature model.

No all-frequency or all-multipole stability theorem is claimed. In a relaxation model a supremum of a real-frequency expression over frequencies need not be attained on a dispersion root. The former bulk viscosity equivalence and any assertion of necessity from that bound are withdrawn.


## Scope of the conclusion

Seven selected polar multipoles and one positive growth-rate example, for the stated three-component equilibrium and zero exchange and viscosity. No all-mode stability classification or necessary bulk-viscosity threshold follows.

[Sources and reproduction](README.md)
