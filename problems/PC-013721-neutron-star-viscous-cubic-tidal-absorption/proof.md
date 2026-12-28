# First-order viscous tidal heating, corrected Zerilli matching and a stratified 130 Hz test

**Partial result for PC-13721.** I obtain the cubic coefficient at first order in the viscosity amplitude, assuming a regular inviscid branch with the stated low-frequency expansion. The corrected work balance gives $8\pi G\omega/9$, and the exterior Wronskian coefficient $-21701/88200$ leaves the finite matching constant $2731/19600$. For a $1.4M_\odot$ SLy4 star at $T_\infty=10^5$ K and stratification 0.01 the formal $k_2^{(3)}(1/r_s)$ is about 0.002668. At 130 Hz the first-order heating diagnostic is 58.54 times its cubic truncation.

I take the viscosity derivative at fixed positive frequency first, then expand that derivative. The formal equality of two terms near 382 Hz gives no interval of accuracy. I withdraw the old local current, the all-orders claim and the suppression estimate for higher powers of viscosity. A uniform low-frequency limit at fixed viscosity, the mode identification near 130 Hz and a damping calculation remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11223#issuecomment-8149833067) · [Martel and Poisson, Eqs. (4.23) and (6.16)](https://arxiv.org/abs/gr-qc/0502028) give the vacuum normalization used in Section 2.4.

## 1. Conventions and result

Consider an isolated, nonrotating relativistic star of gravitational mass $M$, Schwarzschild radius $r_s = 2GM$ ($c = 1$ throughout analytical sections), areal radius $R_*$, and compactness $C \equiv GM/R_* = r_s/(2R_*)$, subjected to a weak external quadrupolar ($\ell = 2$) gravitoelectric tidal field $E_{ij}(t) = \int \frac{d\omega}{2\pi} e^{-i\omega t} E_{ij}(\omega)$ in signature $(-,+,+,+)$. In the worldline EFT [Savić & Vernizzi 2026 (`arXiv:2611.30466`), Apostolidis et al. 2026 (`arXiv:2609.36025`)], the retarded quadrupole response is $Q_{ij}(\omega) = F(\omega) E_{ij}(\omega)$, with the low-frequency expansion
$$F(\omega) = \frac{R_*^5}{3G}\left[k_2^{(0)} + i\omega R_*\, k_2^{(1)} + (\omega R_*)^2 k_2^{(2)}(\mu) + i(\omega R_*)^3 k_2^{(3)}(\mu) + \mathcal{O}\big((\omega R_*)^4\big)\right]. \tag{1.1}$$
In the conventions of Apostolidis et al. (`arXiv:2609.36025`, Eq. 2.13), $K_{+-}^{(E)}(\omega) \equiv F(\omega)$ and the dimensionless worldline Wilson coefficients are related to $k_2^{(n)}$ by the exact dictionary
$$c_E = \frac{1}{3} k_2^{(0)}, \qquad \nu_E = \frac{1}{3C} k_2^{(1)}, \qquad c_{\dot E}(\mu) = \frac{C}{3} k_2^{(2)}(\mu), \qquad \nu_{\dot E}(\mu) = \frac{1}{3} k_2^{(3)}(\mu). \tag{1.2}$$

Scale the dissipative coefficients by a common amplitude $\lambda$. All dissipative coefficients below refer to the term linear in $\lambda$ unless otherwise specified. Evaluate at a fixed real, nonzero, nonresonant frequency with regular strain convergence as in Section 2.4. Only then form the low-frequency expansion of this response, assuming the stated inviscid expansion exists in the weighted norm needed by the integral. In particular we use the stratified expansion as a formal expansion on its specified branch. No interval free of accumulating poles is assumed to follow from the equation of state.

Write $g=\omega r_s$, $x=r_s/r$. Use the two real exterior solutions normalized as in Section 3. The integrated law in Section 2.4 and the exterior expansion give
$$-r_s f(r)\,\mathrm{Im}\big[\Psi_Z^*\Psi_Z'\big] = g\,\mathrm{Im}[A^*B]_{g^1} + g^3\left(\mathrm{Im}[A^*B]_{g^3} - \frac{21701}{88200}\,\mathrm{Im}[A^*B]_{g^1}\right) + \mathcal{O}(g^5). \tag{1.4}$$

Here the bracket denotes the contribution of the indicated order, including its power of $g$. The cross integral defined in (3.21) gives
$$k_2^{(3)}(\mu) = \mathcal{I}_3^{\rm cross} - 2(2C)^2 \frac{a_2}{a_0} k_2^{(1)} - (2C)^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{2731}{19600}\right) k_2^{(1)}, \tag{1.6}$$
   where the scale transformation between any two reference scales $\mu_1, \mu_2$ is exactly
   $$k_2^{(3)}(\mu_2) - k_2^{(3)}(\mu_1) = -(2C)^2 \frac{107}{105}\ln\!\left(\frac{\mu_2}{\mu_1}\right) k_2^{(1)} = -\frac{428}{105} C^2 \ln\!\left(\frac{\mu_2}{\mu_1}\right) k_2^{(1)}. \tag{1.7}$$
   In particular, transforming from $\mu = 1/r_s$ to $\mu = 1/R_*$ shifts $k_2^{(3)}$ by $+\frac{428}{105} C^2 \ln\!\left(\frac{1}{2C}\right) k_2^{(1)} > 0$.

The finite-frequency tests in Section 6 are essential to interpreting these coefficients.

## 2. Linear perturbations and dissipated power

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

For one harmonic $F=e^{-i\omega t}Y_{20}$ with $\int |Y_{20}|^2d\Omega=1$ use the following variation.
$$\delta g_{\mu\nu} = -e^{-i\omega t} Y_{20}(\theta,\phi)\begin{pmatrix} e^{\Phi} H_0(r) & -i\omega H_1(r) & 0 & 0 \\ -i\omega H_1(r) & e^{\Lambda} H_2(r) & 0 & 0 \\ 0 & 0 & r^2 K(r) & 0 \\ 0 & 0 & 0 & r^2 \sin^2\theta\, K(r) \end{pmatrix}. \tag{2.5}$$
Here $g_{\mu\nu}=\bar g_{\mu\nu}+\delta g_{\mu\nu}$ and $h_{\mu\nu}$ in (2.3)–(2.4) remains the fluid projector. Write $F=e^{-i\omega t}Y_{20}$. In particular $\delta g_{tr}=+i\omega H_1 F$. The Lagrangian fluid displacement is
$$\xi^r = \frac{e^{-\Lambda/2}}{r} W(r) F, \qquad \xi^\theta = -\frac{V(r)}{r^2} \partial_\theta F, \qquad \xi^\phi = 0. \tag{2.6}$$
The perturbed four-velocity is $\delta u^r=-i\omega e^{-\Phi/2}\xi^r$, $\delta u^\theta=-i\omega e^{-\Phi/2}\xi^\theta$ and $\delta u^t=-\frac{1}{2}e^{-\Phi/2}H_0 F$. The last sign follows from $2\bar u_\mu\delta u^\mu+\delta g_{\mu\nu}\bar u^\mu\bar u^\nu=0$.

The fractional variation of the metric volume element is $(H_0-H_2-2K)F/2$. In $\Theta=(-g)^{-1/2}\partial_\mu(\sqrt{-g}\,u^\mu)$ the time component of $\delta u^\mu$ cancels the $H_0$ term. The spatial divergence gives $(e^{-\Lambda/2}(rW'+W)+6V)/r^2$ after removing $-i\omega e^{-\Phi/2}F$, since $\nabla^2_{S^2}Y_{20}=-6Y_{20}$. This fixes the minus sign of the spatial metric trace in (2.7). Keeping the metric-rate terms $\partial_t\delta g_{\mu\nu}=-i\omega\delta g_{\mu\nu}$ in (2.4) cancels $H_1$ from the linear expansion and shear, yielding

$$\delta\Theta = -i\omega e^{-\Phi/2}\hat\Theta(r) e^{-i\omega t} Y_{20}, \qquad \hat\Theta(r) = \frac{e^{-\Lambda/2}}{r^2}(r W' + W) + \frac{6 V}{r^2} - \frac{H_2 + 2 K}{2}, \tag{2.7}$$
$$\beta_1 = e^{\Lambda/2} r^2 (H_2 - K) + 6 e^{\Lambda/2} V - 2 r W' + 4 W, \qquad \beta_2 = r V' - 2 V - e^{\Lambda/2} W, \qquad \beta_3 = e^{\Lambda/2} V. \tag{2.8}$$
In terms of $(\beta_1, \beta_2, \beta_3)$, the nonvanishing spatial components of $\delta\sigma_{\mu\nu}$ (stripping $e^{-i\omega t}$) are
$$\delta\sigma_{rr} = \frac{i\omega e^{-\Phi/2 + \Lambda/2}}{3 r^2}\beta_1 Y_{20}, \qquad \delta\sigma_{r\theta} = \frac{i\omega e^{-\Phi/2}}{2 r}\beta_2 \partial_\theta Y_{20},$$
$$\delta\sigma_{\theta\theta} = -\frac{i\omega e^{-\Phi/2 - \Lambda/2}}{6}\beta_1 Y_{20} + i\omega e^{-\Phi/2 - \Lambda/2}\beta_3\big(\partial_\theta^2 + 3\big) Y_{20},$$
$$\delta\sigma_{\phi\phi} = -\frac{i\omega e^{-\Phi/2 - \Lambda/2}}{6}\sin^2\theta\,\beta_1 Y_{20} - i\omega e^{-\Phi/2 - \Lambda/2}\sin^2\theta\,\beta_3\big(\partial_\theta^2 + 3\big) Y_{20}, \tag{2.9}$$
satisfying $g^{\mu\nu}\delta\sigma_{\mu\nu} = 0$ identically, and the angle-integrated local viscous dissipation rate per unit coordinate radius is
$$\int d\Omega\, e^{\Lambda/2} r^2\left(2\eta\,\delta\sigma_{\mu\nu}^*\delta\sigma^{\mu\nu} + \zeta|\delta\Theta|^2\right) = \frac{\omega^2 e^{-\Phi}}{3 r^2 e^{\Lambda/2}}\Big[\eta\big(|\beta_1|^2 + 18|\beta_2|^2 + 72|\beta_3|^2\big) + 3\zeta r^4 e^{\Lambda}|\hat\Theta|^2\Big]\,\mathcal{N}_{20}, \tag{2.10}$$
where $\mathcal{N}_{20} = \int |Y_{20}|^2 d\Omega = 1$ (for orthonormal $Y_{20}$).

### 2.3 Field equations and the inviscid branch

The linearized Einstein equations $\delta G_{\mu\nu} = 8\pi \delta T_{\mu\nu}$ and covariant conservation equations $\delta(\nabla_\mu T^\mu{}_\nu) = 0$ (before expanding in frequency, with geometrized units in the interior equations) reduce to the following closed system:

- **Trace-free angular Einstein equation ($\delta G^\theta{}_\theta - \delta G^\phi{}_\phi$)**:
  $$H_2 - H_0 = -32\pi i\omega\eta e^{-\Phi/2} V. \tag{2.11}$$
- **Mixed $t$-$\theta$ Einstein equation**:
  $$H_1' = e^{\Lambda}\big(H_2 + K - 16\pi(\varepsilon + p) V\big) - \frac{\Phi' - \Lambda'}{2} H_1. \tag{2.12}$$
- **Mixed $t$-$r$ Einstein equation**:
  $$K' = \frac{H_2}{r} + \frac{3 H_1}{r^2} + \left(\frac{\Phi'}{2} - \frac{1}{r}\right) K - \frac{8\pi(\varepsilon + p) e^{\Lambda/2}}{r} W. \tag{2.13}$$
- **Mixed $r$-$\theta$ Einstein equation**:
$$K'=H_0'+\frac{\Phi'}{2}(H_0+H_2)+\frac{H_2-H_0}{r}+\omega^2 e^{-\Phi}H_1-\frac{16\pi i\omega\eta e^{-\Phi/2}}{r}\,\beta_2. \tag{2.14}$$
  In fact the coefficient of $\partial_\theta F$ in $-2\delta G_{r\theta}=-2\delta R_{r\theta}$ is $H_0'-K'+\Phi'(H_0+H_2)/2+(H_2-H_0)/r+\omega^2e^{-\Phi}H_1$. The time term comes from $-e^{-\Phi}\partial_t\partial_\theta\delta g_{tr}/2$ in $\delta R_{r\theta}$. Substitution of (2.9) and solving for $K'$ gives the displayed positive frequency term. In particular, for the inviscid expansion in powers of $\omega^2$, $H_2=H_0$ and
  $$K^{(2)\prime}=H_0^{(2)\prime}+\Phi'H_0^{(2)}+e^{-\Phi}H_1^{(0)},$$
  exactly the expression for **Kp2** in the stratified calculation.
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

### 2.4 Integrated work identity at first order in viscosity

Use the physical metric variation in (2.5) and the displacement (2.6). Thus $\delta u^t=-e^{-\Phi/2} H_0 Y_{20}e^{-i\omega t}/2$. Take real parts of the complex modes, normalize $\int |Y_{20}|^2d\Omega=1$, and write $N=e^{\Phi/2}$, $L=e^{\Lambda/2}$. Assume a regular periodic linear response at fixed real $\omega>0$, conservative adiabatic matter apart from the stated viscous stress, a regular center, no dissipative surface layer, vanishing total material traction at the free surface and ordinary metric junction conditions. The first-order use below requires convergence to the inviscid solution in the weighted strain norm as the viscosity is scaled to zero. A resonance or singular surface limit needs separate analysis.

**Work in the fluid.** In the rest frame the strain is
$$
 E_{ij}=\tfrac12(\delta g_{ij}+D_i\xi_j+D_j\xi_i),\qquad
 \delta\sigma_{ij}=N^{-1}\dot E_{ij}^{\rm TF},\qquad
 \delta\Theta=N^{-1}\mathrm{tr}\dot E .
$$
Here $D$ is the background spatial derivative. These relations follow by differentiating the spatial metric pulled back to the fluid labels, with proper-time derivative $N^{-1}\partial_t$. The projection removes the shift at linear order about the static configuration. The radial diagonal strain amplitude is $(rW'-W)/(L r^2)-H_2/2$, the mean tangential diagonal is $W/(Lr^2)+3V/r^2-K/2$ and $E_{rA}=-\beta_2 D_A Y_{20}/(2r)$ with time factor suppressed. The unit-sphere gradient and trace-free Hessian squared norms are 6 and 12. Thus (2.7)–(2.9) give
$$
 \int d\Omega\, |E^{\rm TF}|^2
 =\frac{|\beta_1|^2+18|\beta_2|^2+72|\beta_3|^2}{6 L^2r^4}.
$$
In (2.10) the prefactor for complex amplitudes is $\omega^2 e^{-\Phi}/(3r^2 L)$ for this normalization, with **no** $4\pi$.

To derive the balance, take the conservative quadratic action about the star, including the Einstein boundary term on a vacuum tube $r=r_b>R_*$. The fluid part is the second variation of $-\int\sqrt{-g}\,\varepsilon(n,s,X)\,d^4x$ at fixed particle labels and advected entropy and composition. In particular a spatial displacement test $\chi$ varies the pulled-back metric by $\mathcal L_\chi g$. The metric test $k$ and displacement test together couple to matter as $\tfrac12 T^{\mu\nu}(k_{\mu\nu}+\mathcal L_\chi g_{\mu\nu})$. Equivalently the displacement term follows by integrating $-\chi_\nu\nabla_\mu T^{\mu\nu}$ by parts. With $\pi^{ij}=-2\eta\delta\sigma^{ij}-\zeta\delta\Theta\,\bar g^{ij}$, the conservative linear equations have residual $-\tfrac12\pi^{ij}(k_{ij}+2D_i\chi_j)$ in the action variation, since the full equations include the extra stress. This weak form includes its surface traction. The material boundary terms cancel for vanishing **total** traction, and the two gravitational boundary terms at a matched interface cancel with opposite normals.

Choose the test to be the coordinate-time derivative of the actual perturbation. Over one period the variation of the conservative quadratic action is zero by time translation. The interior residual per unit time is
$$
 -\int_{\star} N\,dV\,\langle\pi^{ij}\dot E_{ij}\rangle_t
 =\int_{\star}N^2dV\,
 \langle 2\eta\,\delta\sigma_{ij}\delta\sigma^{ij}+\zeta(\delta\Theta)^2\rangle_t
 =\frac{\omega^2}{6}\int_0^{R_*}\frac{\mathcal B}{Lr^2}\,dr ,
$$
where the average uses real fields, $dV=Lr^2dr\,d\Omega$, and
$\mathcal B=\eta(|\beta_1|^2+18|\beta_2|^2+72|\beta_3|^2)+3\zeta r^4 L^2|\hat\Theta|^2$.
The factor $1/2$ from the period average and both lapse factors are essential. This positive work must equal minus the outward gravitational boundary term.

**Vacuum boundary power.** Let $\gamma_{ab}$ be the metric on the tube and $\mathcal K_{ab}$ its extrinsic curvature for the outward normal, with sign $\mathcal K_{ab}=\mathcal L_n\gamma_{ab}/2$. The Einstein–Hilbert plus Gibbons–Hawking–York variation on this timelike boundary gives the cycle-averaged outward power
$$
 P_{\rm out}=\frac{1}{16\pi G}\int d^2x\,
 \left\langle
 \delta\!\left[\sqrt{-\gamma}
 (\mathcal K\gamma^{ab}-\mathcal K^{ab})\right]
 \partial_t\delta\gamma_{ab}\right\rangle_t .
$$
Put $h=H_0=H_2$ in vacuum. The background time and angular mixed curvatures divided by $\sqrt f$ are $\Phi'/2$ and $1/r$. The corresponding variations divided by $\sqrt f$ are
$$
 T=\tfrac12(h'+2\omega^2 H_1/f+h\Phi'/2),\qquad
 A=\tfrac12(-K'+h/r).
$$
For instance the time component uses $\partial_r g_{tt}-2\partial_t g_{rt}$ in the radial decomposition. Put $u=h/2-K$ for the fractional variation of $\sqrt{-\gamma}$ and define $P=A+u/r$, $Q=A+T+(1/r+\Phi'/2)u$. Contracting the two angular components and the time component, and dropping averages of total time derivatives, gives
$$
 P_{\rm out}=\frac{\omega r^2 f}{16\pi G}\operatorname{Im}(P^*h-Q^*K).
$$
Eliminate $h,h',K'$ by the vacuum equations (2.12)–(2.15). The [symbolic check](check_flux.py) gives
$$
 r^2 f\operatorname{Im}(P^*h-Q^*K)
 =\frac{6(r-r_s)}{4r+3r_s}\operatorname{Im}(K^*H_1)
 =3f\operatorname{Im}(\Psi_Z^*\Psi_Z').
$$
Indeed the Zerilli–Moncrief variable in these signs is
$$
 \Psi_Z=-\frac r3\left[K+\frac{2 f}{4+3r_s/r}(h-rK')\right]
 =-\frac{2[r^2 K-(r-r_s)H_1]}{4r+3r_s},
\quad
 W_Z=f(\Psi_Z^*\Psi_Z'-\Psi_Z\Psi_Z^{*\prime})
 =\frac{2(r-r_s)}{4r+3r_s}(K^*H_1-K H_1^*). \tag{2.24}
$$
This power also agrees with the outgoing radiation normalization of [Martel and Poisson, Eqs. (4.23) and (6.16)](https://arxiv.org/abs/gr-qc/0502028), since $24/(64\pi G)$ multiplies the mean squared time derivative for $\ell=2$. The corrected vacuum current in the previous imaginary normalization is $J_{\rm vac}=-64\pi iG P_{\rm out}/\omega=-6W_Z$. For $r_s=1$, $r=3$, $\omega^2=1/18$, $K=1$, $H_1=i$ this gives $W_Z=8i/15$ and $J_{\rm vac}=-16i/5$. The old interior current (2.20)–(2.23) is withdrawn.

The real vacuum potential makes $W_Z$ independent of $r_b$, so the tube can be taken down to $R_*^+$. Scale $(\eta,\zeta)=\epsilon(\eta_0,\zeta_0)$. Equating $-P_{\rm out}$ to the interior work proves the integrated first-order identity
$$
 -f\operatorname{Im}(\Psi_Z^*\Psi_Z')\big|_{R_*^+}
 =\frac{8\pi G\omega}{9}\int_0^{R_*}\frac{\mathcal B_{\rm inv}}{Lr^2}\,dr+o(\epsilon).
$$
Here $\mathcal B_{\rm inv}$ uses the scaled viscosities and inviscid amplitudes at the same forcing. This fixed-frequency conclusion alone does not justify a uniform expansion as $\omega\to0$.

## 3. Exterior Schwarzschild Zerilli Matching, Log Running, and Exact Master Formula

### 3.1 Exact Exterior Zerilli Equation and Dictionary

In the vacuum exterior ($r > R_*$), the $\ell = 2$ Zerilli master function $\Psi_Z(r)$ defined by Eq. (2.24) obeys the exact radial wave equation
$$\frac{d}{dr}\!\left(f(r)\frac{d\Psi_Z}{dr}\right) + \left(\frac{\omega^2}{f(r)} - V_Z(r)\right)\Psi_Z = 0, \qquad V_Z(r) = \frac{96 r^3 + 48 r^2 r_s + 36 r r_s^2 + 9 r_s^3}{r^3(4r + 3r_s)^2}. \tag{3.1}$$
Here $V_Z$ is the potential in the radial divergence equation. With $dr_*/dr=f^{-1}$, the potential in $d^2\Psi_Z/dr_*^2+(\omega^2-f V_Z)\Psi_Z=0$ is $fV_Z$. These two forms differ by multiplication of the entire equation by $f$.
Crucially, eliminating $H_0$ via the vacuum $r$-$r$ constraint (2.15) yields an expression for $\Psi_Z'(r)$ in terms of $(H_1, K)$ that is **strictly independent of $\omega$ to all orders**:
$$\Psi_Z'(r) = \frac{(8 r^4 - 12 r^3 r_s - 3 r^2 r_s^2) K - (24 r^3 - 12 r^2 r_s - 6 r r_s^2 - 6 r_s^3) H_1}{r(r - r_s)(4r + 3r_s)^2}. \tag{3.2}$$
Changing to the inverse radial variable $x \equiv r_s/r \in (0, 2C]$ and rescaling $\Psi_Z(r) = x^2 u(x)$ transforms Eq. (3.1) into the dimensionless ODE (with $g \equiv \omega r_s = 2C\cdot\omega R_*$):
$$x^2(1 - x)\frac{d^2 u}{dx^2} + x(6 - 7x)\frac{du}{dx} - \left[x\, q(x) - \frac{g^2}{x^2(1 - x)}\right] u = 0, \qquad q(x) \equiv \frac{32 + 174 x + 81 x^2}{(4 + 3x)^2}. \tag{3.3}$$

Indeed $d/dr=-(x^2/r_s)d/dx$. Substitution of $\Psi_Z=x^2 u$ into (3.1) and division by $x^4/r_s^2$ give the static zeroth-order coefficient $6-8x-r^2V_Z=-xq(x)$. Equivalently $r^2V_Z=6-8x+xq(x)=(96+48x+36x^2+9x^3)/(4+3x)^2$. The numerical equation in the exterior solver is (3.3).
Note that Eq. (3.3) is self-adjoint in Sturm–Liouville form $\frac{d}{dx}\big[x^6(1-x)u'\big] - \big[x^5 q(x) - \frac{g^2 x^2}{1-x}\big] u = 0$, so its exact conserved Wronskian is
$$-r_s f(r)\,\mathrm{Im}\big[\Psi_Z^*\Psi_Z'\big] = +x^6(1 - x)\,\mathrm{Im}\big[u^*(x) u'(x)\big] = \text{const}\quad (\forall\, x \in (0, 2C]). \tag{3.4}$$

### 3.2 Canonical Low-Frequency Expansion Through $\mathcal{O}(g^3)$ and Exact Wronskian Theorem

Following Apostolidis et al. (`arXiv:2609.36025`, App. B, Eq. B.9), we expand the two linearly independent real solutions of Eq. (3.3) in powers of $g^2$:
$$u(x, g) = A(\omega)\Big[\Phi_+^{(0)}(x) + g^2 \Phi_+^{(2)}(x) + \mathcal{O}(g^4)\Big] + B(\omega)\Big[\Phi_-^{(0)}(x) + g^2 \Phi_-^{(2)}(x) + \mathcal{O}(g^4)\Big], \tag{3.5}$$
where the exact static growing and decaying solutions are
$$\Phi_+^{(0)}(x) = \frac{4 + 6x - 3x^3}{x^5(4 + 3x)} = \frac{1}{x^5} + \frac{3}{4 x^4} - \frac{9}{16 x^3} + \cdots, \tag{3.6}$$
$$\Phi_-^{(0)}(x) = -\frac{x(12 + 24x + 13x^2) + 3(4 + 6x - 3x^3)\ln(1 - x)}{3 x^5(4 + 3x)} = \frac{1}{5} + \frac{1}{15} x + \frac{87}{560} x^2 + O(x^3), \tag{3.7}$$
normalized to unit static Wronskian:
$$W_0 \equiv x^6(1 - x)\big(\Phi_+^{(0)}\Phi_-^{(0)\prime} - \Phi_-^{(0)}\Phi_+^{(0)\prime}\big) \equiv 1. \tag{3.8}$$
(In static Regge–Wheeler variables, $A = 1, B = 0$ corresponds to $H_0(r) = -\frac{6}{r_s^3}r(r - r_s)$; hence Savić & Vernizzi's unit static tidal field $H_0 \to r^2$ has $a_0 = -r_s^3/6$.)

The $\mathcal{O}(g^2)$ particular solutions $\Phi_\pm^{(2)}(x)$ satisfy the inhomogeneous ODE
$$\frac{d}{dx}\big[x^6(1-x)\Phi_\pm^{(2)\prime}\big] - x^5 q(x)\Phi_\pm^{(2)} = -\frac{x^2}{1-x}\Phi_\pm^{(0)}(x), \tag{3.9}$$
For the growing branch the nonlogarithmic coefficients at the two resonant powers $x^{-5}$ and $x^0$ are set to zero. For the decaying branch no $x^{-5}$ homogeneous term is admitted, and the nonlogarithmic coefficient of $x^0$ is set to zero. These choices fix both homogeneous additions and give the series used in the numerical matching.
$$\Phi_+^{(2)}(x) = -\frac{1}{14 x^7} - \frac{67}{168 x^6} + \frac{107}{210}\frac{\ln x}{x^5} + \left(\frac{107}{280}\ln x + \frac{1039}{960}\right)\frac{1}{x^4} + \left(-\frac{321}{1120}\ln x + \frac{1803}{1792}\right)\frac{1}{x^3} + \left(-\frac{107}{640}\ln x + \frac{4463}{15360}\right)\frac{1}{x^2} + \left(\frac{321}{2560}\ln x + \frac{9617}{20480}\right)\frac{1}{x} - \frac{3011}{10240}\ln x + \mathcal{O}(x\ln x), \tag{3.10}$$
$$\Phi_-^{(2)}(x) = \frac{1}{30 x^2} + \frac{7}{60 x} - \frac{107}{1050}\ln x + \left(-\frac{107}{3150}\ln x - \frac{21389}{604800}\right)x + \left(-\frac{3103}{39200}\ln x - \frac{18253}{219520}\right)x^2 + \mathcal{O}(x^3\ln x). \tag{3.11}$$
Note the exact logarithmic running coefficient: since $\Phi_+^{(0)} \sim x^{-5}$ and $\Phi_-^{(0)} \sim \frac{1}{5}$, the $\ln x$ terms at leading order in Eqs. (3.10)–(3.11) are $+\frac{107}{210}\ln x\cdot\Phi_+^{(0)}$ and $-\frac{107}{210}\ln x\cdot\Phi_-^{(0)}$ respectively, reflecting the exact $\beta$-function $\frac{d}{d\ln\mu}\big(\frac{B}{A}\big) \supset -\frac{107}{105} g^2 \frac{B}{A}$!

A direct coefficient calculation also fixes the cubic flux correction. Write $\Phi^{(2)}=\sum_j x^j h_j$, $h_j=c_j+\ell_j\ln x$, $q=\sum_{k\ge0}q_k x^k$. After division of (3.9) by $x^4$ the recurrence is
$$j(j+5)h_j+(2j+5)\ell_j=(j-1)(j+5)h_{j-1}+(2j+4)\ell_{j-1}
 +\sum_{k\ge0}q_k h_{j-1-k}-[x^j]\frac{\Phi^{(0)}}{x^2(1-x)}.$$
The lower limits are $j=-7$ and $-2$ on the growing and decaying branches, respectively, with zero coefficients below them. At resonance use the normalization above. For $W_2=[g^2]W(g)$, differentiating the Wronskian shows $W_2'=0$ by (3.9). Thus only the constant term at small $x$ is needed. In $x^6(1-x)(P Q'-Q P')$, only powers with indices summing to $-5$ or $-6$ contribute to the constant part. Taking $(P,Q)=(\Phi_+^{(2)},\Phi_-^{(0)})$ and $(\Phi_+^{(0)},\Phi_-^{(2)})$ therefore uses only the first three powers of each series, including the derivatives of their logarithms. The result is
$$W(g) \equiv x^6(1 - x)\Big[(\Phi_+^{(0)} + g^2\Phi_+^{(2)})(\Phi_-^{(0)\prime} + g^2\Phi_-^{(2)\prime}) - (\Phi_-^{(0)} + g^2\Phi_-^{(2)})(\Phi_+^{(0)\prime} + g^2\Phi_+^{(2)\prime})\Big] = 1 - \frac{21701}{88200} g^2 + \mathcal{O}(g^4), \tag{3.12}$$
The independent [symbolic check](check_zerilli.py) constructs the perturbed connection and mixed Ricci component from (2.5), checks (2.7), recovers (4.3) and (4.8) with the stated sign of $K^{(2)\prime}$, tests both static exterior solutions, generates the two sourced series through $x^2$, and evaluates $W_2$ as a rational number. The finite-frequency test in Suite 1 is a numerical cross-check. Substituting (3.5) into (3.4) gives
$$-r_s f(r)\,\mathrm{Im}\big[\Psi_Z^*\Psi_Z'\big] = W(g)\,\mathrm{Im}\big[A^*(\omega) B(\omega)\big] = \left(1 - \frac{21701}{88200} g^2\right)\mathrm{Im}\big[A^*(\omega) B(\omega)\big] + \mathcal{O}(g^5). \tag{3.13}$$

### 3.3 Worldline EFT Renormalization and Derivation of the Relativistic Master Formula

In the minimal-subtraction worldline EFT matching of Apostolidis et al. (`arXiv:2609.36025`, Eq. B.13), the renormalized retarded tidal response $\bar K_{+-}^{(E)}(\omega;\mu) = \frac{R_*^5}{3G} k_2(\omega;\mu)$ is related to the exterior Zerilli amplitude ratio $B(\omega)/A(\omega)$ through $\mathcal{O}(\omega^3)$ by
$$k_2(\omega;\mu) = \frac{8 C^5}{15}\left\{\frac{B(\omega)}{A(\omega)}\left[1 - g^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{67981}{176400}\right)\right] - g^2\left(\ln(\mu r_s) + \frac{1015283}{1032192}\right)\right\} + \mathcal{O}(\omega^4). \tag{3.14}$$

Taking the imaginary part of Eq. (3.14) for real $\omega > 0$ kills the real conservative contact term $-g^2(\ln(\mu r_s) + \frac{1015283}{1032192})$, leaving
$$\mathrm{Im}\big[k_2(\omega;\mu)\big] = \frac{8 C^5}{15}\,\frac{\mathrm{Im}[A^*(\omega) B(\omega)]}{|A(\omega)|^2}\left[1 - g^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{67981}{176400}\right)\right] + \mathcal{O}(\omega^5). \tag{3.15}$$
Now substitute $\mathrm{Im}[A^* B] = \frac{-r_s f(R_*)\,\mathrm{Im}[\Psi_Z^*(R_*)\Psi_Z'(R_*)]}{1 - \frac{21701}{88200} g^2}$ from Eq. (3.13) and apply the exact rational cancellation
$$\frac{1 - g^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{67981}{176400}\right)}{1 - \frac{21701}{88200} g^2} = 1 - g^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{2731}{19600}\right) + \mathcal{O}(g^4). \tag{3.16}$$
Use the integrated work identity in Section 2.4 in (3.15)–(3.16). At first order in the viscosity amplitude this yields the following expansion through cubic order.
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
For an independent algebraic check write $y=\omega R_*$, $g=2Cy$, and $I_{\rm diss}=I_0+2y^2 J_{02}+O(y^4)$, so $J_{02}$ is the cross integral in (3.21) divided by $R_*^2$ before the prefactor. At first order in viscosity the cubic coefficient in (3.17) is proportional to
  $$\frac{2J_{02}}{a_0^2}
     -\frac{(2C)^2 I_0}{a_0^2}
       \left(\frac{2a_2}{a_0}+\frac{107}{105}\ln(\mu r_s)+\frac{67981}{176400}+W_2\right).$$
  The common prefactor is $(8 C^5/15)\,8\pi G r_s/(9R_*)$. Using $W_2=-21701/88200$ gives $67981/176400+W_2=2731/19600$. Multiplying the full inviscid solution by $1+c g^2$ shifts $a_2$ by $ca_0$ and $J_{02}$ by $c(2C)^2 I_0$, leaving the cubic coefficient unchanged. The corrected metric convention and potential align the displayed equations with the systems used to compute these coefficients.

---

## 4. Interior expansions on the inviscid branches

### 4.1 Exact Relativistic Buoyancy–Vorticity Equation

Eliminating $\delta p$ and $\delta\varepsilon$ from the radial Euler equation (2.19) using Eqs. (2.17)–(2.18) and the background TOV identity $p' = -\frac{\varepsilon+p}{2}\Phi'$ cancels $H_0$ and $H_0'$ identically, yielding the **linearized relativistic buoyancy–vorticity equation**:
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

As a numerical cross-check on selected polytropes, we solve the inhomogeneous complex viscous system at linear order in the viscosity amplitude. This tests the work formula on these examples.
- In Lindblom–Detweiler variables $(H_1, K, W, X)$ with $X \equiv -e^{\Phi/2}\Delta p$, the imaginary $\mathcal{O}(\eta^1)$ perturbation $(H_{1,v}, K_v, W_v, X_v)$ obeys the inhomogeneous 4-ODE system driven by $\delta H_{2,v} = -32\pi\omega\eta e^{-\Phi/2} V^{(0)}$, $H_{0,\rm vis}$, $C_{\theta,\rm vis}$, and $S_{X,\rm vis}$ (derived symbolically in full GR and implemented verbatim in `verify_all.py` Suite 3), with regular central initiation $X_v(r_{\rm min}) = -4\pi\omega\eta_c(3\varepsilon_c + 2p_c) w_0 r_{\rm min}^2$ and free-surface condition $X_v(R_*) = 0$.
- Matching the resulting surface $(H_{1,v}(R_*), K_v(R_*))$ directly to the exterior Zerilli amplitudes $(A_1, B_1)$ extracts $\mathrm{Im}[k_2(\omega;\mu)]$ directly via Eq. (3.15) with $(A_0 B_1 - B_0 A_1)/A_0^2$.

For the $n=1$ polytrope at $C = 0.15$ ($\mu = 1/r_s$), Method A and Method B agree across both regimes (`verify_all.py` Suite 3):
- **Barotropic ($N = 0$)**: $k_2^{(1)}$ agrees to $2.13\times 10^{-8}$ ($9.71309903$ vs $9.71309882$); $k_2^{(3)}$ agrees to $1.32\times 10^{-5}$ ($82.89687$ vs $82.89797$).
- **Stratified, $\delta_{\rm strat}=0.10$.** In this replay the largest reported relative flux residual is $3.10\times10^{-7}$. The two fits give $106.70952$ and $106.70674$ for the cubic term, compared to $106.77025$ from the expansion, relative differences about $5.69\times10^{-4}$ and $5.95\times10^{-4}$.

## 5. Exact Newtonian Incompressible Benchmark ($C \to 0$) and Viscosity Scaling

### 5.1 Exact Closed-Form Perturbative Kelvin Benchmark

For a uniform-density incompressible Newtonian sphere ($\rho = \rho_0 = \frac{3M}{4\pi R_*^3}$, $1/c_{\rm eq}^2 = 1/c_{\rm ad}^2 = 0$, constant $\eta$), the static tide is purely irrotational ($\mathcal{C}_0 \equiv 0$, so the barotropic and stratified branches coincide identically), with quadrupolar Kelvin $f$-mode frequency $\omega_f^2 = \frac{4}{5}\frac{GM}{R_*^3}$ ($(\omega_f R_*)^2 = \frac{4}{5}C$) and Lamb viscous damping rate $\gamma_2 = 5\eta/(\rho_0 R_*^2) = \frac{20\pi}{3}\frac{\eta R_*}{M}$. In the perturbative small-viscosity regime ($\eta \to 0$ first, corresponding to astrophysical Reynolds numbers $\mathrm{Re} = \omega R_*^2/\nu \gg 1$), the response is the exact damped Kelvin oscillator
$$k_2^{\rm Kelvin}(\omega) = \frac{3/4}{1 - \omega^2/\omega_f^2 - 2 i \gamma_2 \omega / \omega_f^2} = \frac{3}{4} + i\omega R_*\, k_2^{(1)} + (\omega R_*)^2\left[\frac{15}{16 C} - \frac{4}{3}(k_2^{(1)})^2\right] + i(\omega R_*)^3\left[\frac{5}{2C} k_2^{(1)} - \frac{16}{9}(k_2^{(1)})^3\right] + \mathcal{O}(\omega^4), \tag{5.1}$$
giving the exact closed-form rational benchmarks:
$$k_2^{(0)} = \frac{3}{4}, \qquad k_2^{(1)} = \frac{25\pi}{2}\frac{\eta R_*^3}{GM^2}, \qquad k_2^{(2)}\Big|_{\eta=0} = \frac{15}{16 C}, \qquad k_2^{(3)}\Big|_{\rm lin} = \frac{5}{2C} k_2^{(1)} = \frac{125\pi}{4}\frac{\eta R_*^4}{G^2 M^3}, \qquad k_2^{(3)}\Big|_{\eta^3} = -\frac{16}{9}\big(k_2^{(1)}\big)^3. \tag{5.2}$$

Evaluating the relativistic solver on the analytical Schwarzschild interior constant-density star across $C \in [0.002, 0.20]$ (`verify_all.py` Suite 2) confirms smooth convergence to every exact rational limit in Eq. (5.2):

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

### 5.2 Limits

The incompressible benchmark is used only at first order in viscosity. At fixed viscosity the hydrodynamic response can involve scales such as $\nu/R_*^2$. The expansion in Section 3 neither interchanges the two limits nor bounds the omitted powers of viscosity.

## 6. Numerical coefficients for specified stellar models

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

We adopt the analytic EOS fits of **SLy4** [Haensel & Potekhin 2004 (`astro-ph/0408324`), Eq. 14 & Table 1] and **BSk24** [Pearson et al. 2018 (`arXiv:1903.04981`), Eq. C4 & Table C2] together with the Savić & Vernizzi (`arXiv:2611.30466`, Eq. 58) core electron-scattering shear viscosity at isothermal redshifted Tolman temperature $T(r) = T_\infty e^{-\Phi(r)/2}$ with $T_\infty = 10^5\,\mathrm{K}$:
$$\eta_{\rm cgs}(r) = 6\times 10^{26}\left(\frac{\varepsilon(r)/c^2}{10^{15}\,\mathrm{g\,cm^{-3}}}\right)^2\left(\frac{T_\infty}{10^5\,\mathrm{K}}\right)^{-2} e^{\Phi(r)}\,\mathrm{g\,cm^{-1}\,s^{-1}}. \tag{6.1}$$
At $M = 1.4\,M_\odot$ and $T_\infty = 10^5\,\mathrm{K}$, our self-contained TOV + static-tide solver calibrates directly against Savić & Vernizzi (`2611.30466`, Table 1):
- **SLy4 ($1.4\,M_\odot$)**: $R_* = 11.700\,\mathrm{km}$ (vs $11.69\,\mathrm{km}$), $C = 0.1767$ (vs $0.177$), $k_2^{(0)} = 0.07673$ (vs $0.0775$), $k_2^{(1,\rm strat)} = 2.340\times 10^{-5}$ (vs $2.36\times 10^{-5}$, $0.87\%$ agreement).
- **BSk24 ($1.4\,M_\odot$)**: $R_* = 12.589\,\mathrm{km}$ (vs $12.57\,\mathrm{km}$), $C = 0.1642$ (vs $0.164$), $k_2^{(0)} = 0.09326$ (vs $0.0931$), $k_2^{(1,\rm strat)} = 2.470\times 10^{-5}$ (vs $2.47\times 10^{-5}$, $0.016\%$ agreement).

The column $f_*=(c/2\pi R_*)\sqrt{|k_2^{(1)}/k_2^{(3)}|}$ gives the frequency at which the magnitudes of the two retained terms agree. The truncation test below rules out interpreting it as a general accuracy threshold.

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

### What is expanded, and what the formal equality frequency measures

Introduce an amplitude $\lambda$ by $\eta\mapsto\lambda\eta$, keeping the background and stratification fixed. At fixed nonzero forcing frequency where the forced inviscid problem is regular, take the coefficient of $\lambda$ first. Only then expand this coefficient in $z=2\pi f R_*/c$. For the viscous contribution, write
$$
\mathcal H(f)=\frac{1}{z}\left.\frac{\partial\,\mathrm{Im}\,k_2(f;\lambda)}{\partial\lambda}\right|_{\lambda=0},
\qquad
\mathcal H_{[3]}(f)=k_2^{(1)}+z^2 k_2^{(3)}(1/r_s).
$$
Here the two tabulated coefficients include the chosen reference shear profile once. At this order the explicit viscosity in the heating integral multiplies the squared strain of the inviscid forced solution. The calculation gives no uniform estimate of the effect of damping on that solution, especially close to a pole. Even for a regular linear system $(L_0+\lambda L_1)y=s$, repeated insertions involve successive powers of $L_0^{-1}L_1$. A single projected first-order response does not bound that operator. We withdraw the proposed suppression factor based on $(k_2^{(1)})^3/k_2^{(3)}$. A Kelvin oscillator identity cannot establish such a bound for a stratified star, and a frequency expansion at fixed viscosity can select a different limit.

In the tables, $f_*=(c/2\pi R_*)\sqrt{|k_2^{(1)}/k_2^{(3)}|}$ only solves $|z^2 k_2^{(3)}|=|k_2^{(1)}|$ at the indicated matching scale. A common multiplicative temperature factor cancels in this estimate. The ratio $(f/f_*)^2$ compares the two retained terms and gives no bound on the omitted frequency dependence. In particular the estimate does not determine a ten-percent accuracy range or locate a stellar mode.

**Finite-frequency check.** For the $1.4\,M_\odot$ SLy4 model at $T_\infty=10^5\,\mathrm K$ with constant $\delta_{\rm strat}=0.01$, Suite 5 solves the four inviscid interior ODEs at each indicated frequency. It matches the center and surface bases at $0.5R_*$, imposes vanishing Lagrangian pressure perturbation at $0.9999R_*$, and evaluates the shear integral on 2,000 radial points. The exterior basis and conversion factor retain terms through $g^2$, where $g=z r_s/R_*$. With $I(f)$ the shear integral in (1.3) and $A(f)$ the growing-basis coefficient, the diagnostic in geometric units is
$$
\mathcal H_{\rm heat}(f)=\frac{8C^5}{15}\frac{8\pi r_s I(f)}{9R_* A(f)^2}
\left(1-\frac{2731}{19600}g^2\right).
$$
The interior strain and $A(f)$ retain their frequency dependence. Both columns remain first order in viscosity.

| $f$ (Hz) | $\mathcal H_{\rm heat}$ | $\mathcal H_{[3]}$ | heating / truncation |
|---:|---:|---:|---:|
| 120 | $3.114963\times10^{-5}$ | $2.570512\times10^{-5}$ | 1.211807 |
| 130 | $1.528377\times10^{-3}$ | $2.610624\times10^{-5}$ | 58.544504 |
| 140 | $2.184309\times10^{-5}$ | $2.653946\times10^{-5}$ | 0.823042 |

At 130 Hz the retained correction is 11.59% of the linear term and the formal $f_*$ is about 382 Hz. The 130 Hz value persists on doubling the grid to 4,000 points. At this resolution the heating response is $1.52837710\times10^{-3}$ with the original matching point and with it moved to $0.45R_*$. Keeping the original matching point and moving the outer boundary to $0.99995R_*$ gives $1.52837711\times10^{-3}$. These checks probe numerical sensitivity only. No mode or damping-width calculation is supplied, so no specific resonance or physical breakdown frequency is inferred.

A separate derivative check on the 2,000-point 130 Hz run replaces the spline derivative in the second shear invariant with the inviscid identity
$$
V'=\Phi'V-\frac{e^{\Lambda/2}}r W+H_1+
\frac{\Phi'\delta_{\rm strat}e^{\Phi/2}X}{2c_{\rm eq}^2\omega^2(\varepsilon+p)},
\qquad X=-e^{\Phi/2}\Delta p .
$$
This gives $1.528377103\times10^{-3}$ for the same heating diagnostic. It tests differentiation only, since both evaluations use the same inviscid solution.

## 7. Causal Israel–Stewart Extension and Causality/Passivity Dispersion Relations

### 7.1 Additive Shift from Causal Israel–Stewart Shear Relaxation Time $\tau_\eta$

In causal relativistic second-order hydrodynamics (Israel–Stewart theory), the shear stress obeys $\tau_\eta u^\alpha\nabla_\alpha\Pi_{\mu\nu} + \Pi_{\mu\nu} = -2\eta\sigma_{\mu\nu}$. For a harmonic perturbation on the static TOV metric, the local proper frequency is $\omega_{\rm loc}(r) = e^{-\Phi(r)/2}\omega$, so the effective complex viscosity becomes
$$\eta_{\rm eff}(r, \omega) = \frac{\eta(r)}{1 - i\omega\tau_\eta(r) e^{-\Phi(r)/2}} = \eta(r)\Big[1 + i\omega\tau_\eta e^{-\Phi/2} - \omega^2\tau_\eta^2 e^{-\Phi} + \mathcal{O}(\omega^3)\Big]. \tag{7.1}$$
Because the $\mathcal{O}(i\omega\tau_\eta)$ term is purely real-even (shifting $k_2^{(2)}$ at $\mathcal{O}(\eta\tau_\eta)$) while the $-\omega^2\tau_\eta^2 e^{-\Phi}$ term directly suppresses the real dissipative part $\mathrm{Re}[\eta_{\rm eff}] = \frac{\eta}{1 + \omega^2\tau_\eta^2 e^{-\Phi}}$, inserting Eq. (7.1) into the first-order work formula of Section 2.4 yields the linear-viscosity shift to $k_2^{(3)}$:
$$\Delta k_2^{(3)}\Big|_{\rm IS} = -\frac{8\pi G}{15 R_*^8}\int_0^{R_*} dr\,\frac{\eta(r)\tau_\eta(r)^2 e^{-\Phi(r) - \Lambda(r)/2}}{r^2}\mathcal{B}^{(0)}(r) = -c_{\rm IS}\left(\frac{\tau_\eta}{R_*}\right)^2 k_2^{(1)}\quad (\text{for uniform }\tau_\eta), \tag{7.2}$$
where $c_{\rm IS} \equiv \langle e^{-\Phi}\rangle_{\rm diss} > 1$ is the dissipation-weighted redshift factor reported in Tables 6.1 and 6.2b ($c_{\rm IS} = 1.935$ for SLy4 and $1.804$ for BSk24 at $1.4\,M_\odot$). For core electron-scattering viscosity in degenerate neutron-star matter, $\tau_\eta \sim \eta/P_e \sim 10^{-8}\text{–}10^{-6}\,\mathrm{s}$, whereas $R_*/c \approx 4\times 10^{-5}\,\mathrm{s}$; hence $|\Delta k_2^{(3)}|_{\rm IS}/k_2^{(3)} \lesssim 10^{-5}\text{–}10^{-8}$, strictly negligible compared to the dynamical hydrodynamic contribution.

### 7.2 Causality/Passivity Arc Dispersion Relations (Apostolidis et al. Sec. 6)

In the dispersive arc formalism of Apostolidis et al. (`arXiv:2609.36025`, Sec. 6), decomposing $\mathrm{Im}[F(\omega)] = \sigma_N^<(\omega) + \sigma_N^>(\omega)$ into the first $N$ dissipative coefficients $\tilde\lambda_{2k+1} = \frac{R_*^{6+2k}}{3G} k_2^{(2k+1)}$ ($k = 0, \dots, N-1$) and the infinite dissipative tail $\sigma_N^>(\omega) = \sum_{k=N}^\infty \tilde\lambda_{2k+1}\omega^{2k+1}$ expresses the $N+1$ low-energy arcs ($n = 0, \dots, N$) at scale $\Omega$ as
$$m_n \equiv \Omega^{2n} a_{2n}(\Omega) = g_{2n} - \sum_{k=0}^{N-1}\frac{g_{2k+1}}{2(k-n)+1} - \sum_{j=0}^{N-n} b_j^{N-n}\alpha_j \ge 0, \qquad \tilde m_0 = \sum_{k=0}^{N-1}\frac{g_{2k+1}}{2k+1} + \sum_{j=0}^{N} b_j^N\alpha_j \ge 0, \tag{7.3}$$
where $g_{2k} = \lambda_{2k}\Omega^{2k}$, $g_{2k+1} = \frac{2}{\pi}\tilde\lambda_{2k+1}\Omega^{2k+1}$, and $\alpha_j$ are shifted-Legendre moments of $\rho(x) = \frac{1}{\pi x^{N+1}}\sigma_N^>(\Omega\sqrt{x})$ with $b_j^n = \int_0^1 x^n P_j(2x-1)\,dx$.

Supplying our computed $k_2^{(3)}(\mu)$ advances the known odd-parity input from $N=1$ ($\{k_2^{(0)}, k_2^{(1)}\}$) to $N=2$ ($\{k_2^{(0)}, k_2^{(1)}, k_2^{(2)}, k_2^{(3)}\}$), fixing $g_3 = \frac{2}{\pi}\frac{R_*^8}{3G} k_2^{(3)}\Omega^3 > 0$. However, as proved in Sec. 6 of `2609.36025` and verified explicitly at both $N=1$ and $N=2$ by linear-programming duality in `verify_all.py` Suite 6, the dual LP for bounding $g_{2N}$ (whether $g_2$ at $N=1$ or $g_4$ at $N=2$) remains **strictly infeasible** for both upper and lower bounds because a narrow positive bump in $\rho(x)$ near $x \to 0$ with height $\bar\rho/\delta^{N+1/2}$ keeps $\mathrm{Im}[F] \ge 0$ and leaves lower moments unaffected while shifting $m_N$ arbitrarily. Thus, while our computation provides the exact first running odd-parity EFT coupling $\nu_{\dot E}(\mu)$ and demonstrates quantitatively that $|g_3|/g_0 \lesssim 10^{-3}(\Omega/\omega_{\rm mode})^3 \ll 1$ for realistic neutron stars, removing the dispersion-relation obstruction requires an additional physical UV/IR bound on the entire odd-parity tail $\sigma_N^>(\omega)$ (such as weak-viscosity perturbation theory).

## 8. Sources

- **Savić & Vernizzi (2026)**: *"Tidal Heating and Dissipative Love Numbers of Neutron Stars"* (`https://arxiv.org/abs/2611.30466`).
- **Apostolidis, Longo, Salehian & Santoni (2026)**: *"Toward the CompactHedron: Bounds on Neutron Stars from Microscopic Principles"* (`https://arxiv.org/abs/2609.36025`).
- **Saketh, Zhou, Ghosh, Steinhoff & Chatterjee (2024/2026)**: *"Investigating tidal heating in neutron stars via gravitational Raman scattering"* (`https://arxiv.org/abs/2407.08327`, Phys. Rev. D 110, 103001).
- **Apostolidis, De Luca, Gualtieri, Katagiri, Pani & Santoni (2026)**: *"Dynamical tidal Love numbers of neutron stars in general relativity"* (`https://arxiv.org/abs/2606.19446`).
- **Haensel & Potekhin (2004)**: *"Analytical representations of unified equations of state of neutron-star matter"* (`https://arxiv.org/abs/astro-ph/0408324`, Astron. Astrophys. 428, 191).
- **Pearson, Chamel, Potekhin, Fantina, Ducoin, Dutta & Goriely (2018/2019)**: *"Unified equations of state for cold non-accreting neutron stars with Brussels-Montreal functionals – I. Role of symmetry energy"* (`https://arxiv.org/abs/1903.04981`, MNRAS 481, 2994).

- [Martel and Poisson, Eqs. (4.23) and (6.16)](https://arxiv.org/abs/gr-qc/0502028) give the vacuum normalization used in Section 2.4.
