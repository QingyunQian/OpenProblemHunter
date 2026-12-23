# Affirmative Resolution of PC-011081: Nonzero Steady Thermal Radiative Torque on an Axisymmetric Enclosed Reciprocal Rotor

## Executive Summary and Verdict

**Verdict: YES.** Thermal electromagnetic fluctuations between a stationary, passive, Lorentz-reciprocal, axisymmetric rotor (Body 1, temperature $`T_1`$) and an optically thick, stationary, passive, Lorentz-reciprocal enclosing body (Body 2, temperature $`T_2 \neq T_1`$) separated by a vacuum gap **can produce a strictly nonzero steady axial torque $`\tau_z^{(1)} \neq 0`$** on the rotor about its symmetry axis.

While Lorentz reciprocity forces the steady torque to vanish identically when *both* bodies are rotationally symmetric about the same axis (as established in Shah *et al.*, `arXiv:2608.24967`, Sec. II E, Eqs. (14)–(17)), reciprocity does **not** force cancellation once the enclosure mixes different azimuthal angular-momentum orders ($`[\mathbb{J}_z, \mathbb{T}_2] \neq 0`$) in a manner that breaks all mirror symmetries containing the rotor axis (2D planar chirality) and is neither lossless nor perfectly blackbody-absorbing.

We establish this affirmatively at five complementary levels of rigor, all verified end-to-end in [verify_all.py](verify_all.py) (with verbatim execution output in [verification_output.txt](verification_output.txt)):

1. **Exact Scattering-Matrix Mechanism and General Necessary Conditions (Section 1):** From Maxwell's equations, Rytov fluctuational electrodynamics, and the Krüger–Bimonte–Emig–Kardar trace formalism (`arXiv:1207.0374`, `arXiv:2608.24967`), we derive the exact vacuum-gap scattering-matrix formula for the steady torque $`\tau_z^{(1)}(T_1, T_2)`$ and prove algebraically to all orders that equilibrium and zero-point torques vanish identically ($`\mathcal{J}_1^{(1)}(\omega) + \mathcal{J}_2^{(1)}(\omega) \equiv 0`$). We pinpoint why reciprocity fails to cancel $`\mathcal{J}(\omega)`$ when $`[L_z, S_2] \neq 0`$: Lorentz reciprocity constrains $`(S_2)_{-n,-m} = (-1)^{m+n}(S_2)_{mn}`$, which does **not** force $`|(S_2)_{mn}| = |(S_2)_{nm}|`$ (and imposes no constraint whatsoever relating $`(S_2)_{+1,-1}`$ to $`(S_2)_{-1,+1}`$). Physically, the torque vanishes at first Born order $`O(\mathbb{T}_1)`$ (empty-cavity equilibrium), and arises at multiple-scattering order $`O(\mathbb{T}_1^2)`$ via chiral back-scattering and self-shadowing.
2. **Purely Analytical, Zero-Numerics 3D Existence Proof (Section 2, Theorem 1):** We construct an explicit finite 3D homogeneous, isotropic, causal Lorentz-oscillator sphere ($`r \le R_1`$, $`\mu_1 = 1`$) inside a concentric vacuum gap ($`R_1 < r < R_2`$) surrounded by a single connected, optically thick, semi-infinite 3D bulk enclosure ($`r \ge R_2`$, $`\mu_2 = 1`$) with smooth, local, isotropic, causal, passive permittivity $`\varepsilon_2(\theta,\phi;\omega) = 1 + w_A(\theta,\phi)\chi_A(\omega) + w_B(\theta,\phi)\chi_B(\omega)`$ exhibiting exact $`C_{2h}`$ symmetry (forcing $`\mathbf{F}^{(1)} \equiv \mathbf{0}`$ and $`\tau_x^{(1)} = \tau_y^{(1)} \equiv 0`$, i.e., a *pure* axial torque). We derive the exact closed-form retarded and quasistatic asymptotic torque density $`\mathcal{J}(\omega)`$ and prove that for equal oscillator dampings ($`\gamma_A = \gamma_B = \gamma > 0`$) and unequal resonances ($`\omega_{0A} > \omega_{0B} > 0`$), $`\mathcal{J}(\omega)`$ has a **strictly constant sign at every frequency $`\omega \in (0,\infty)`$**, rigorously proving $`\tau_z^{(1)}(T_1, T_2) \neq 0`$ for *every* $`T_1 \neq T_2`$.
3. **All-Orders Exact 3D Bulk Riccati-ODE Solution, Direct 3D Stress-Tensor Verification, and Full Frequency Integration (Section 3, Theorem 2):** For a macroscopic finite-thickness 3D bulk chiral enclosure ($`R_1 = 3\,\mu\text{m}`$, $`R_2 = 7\,\mu\text{m}`$, $`R_3 = 10\,\mu\text{m}`$, $`T_1 = 300\text{ K}`$, $`T_2 = 600\text{ K}`$), we solve the exact coupled 3D vector-spherical-wave (VSW) Maxwell equations to all multiple-scattering orders, verify 13–14 digit agreement against direct 3D Maxwell stress-tensor and Poynting-vector surface integrals on two vacuum spheres ($`r = 0.85\,L_0, 1.15\,L_0`$), confirm $`\mathcal{J}(\omega) < 0`$ across the entire spectrum with reciprocity residuals $`< 1.1 \times 10^{-15}`$, and obtain a converged macroscopic steady axial torque $`\tau_z^{(1)} = -2.106090 \times 10^{-24}\text{ N}\cdot\text{m}`$ (angular acceleration $\approx 2.07\text{ rad/s}^2$ for density $`2500\text{ kg/m}^3`$) and heat transfer $`H^{(1)} = 2.284057 \times 10^{-7}\text{ W}`$.
4. **50-Digit Arbitrary-Precision Certification with Exact Rational Gaunt Matrices (Section 4, Theorem 3):** Using exact `SymPy` rational angular integration and 50-digit `mpmath` arithmetic for a 3D sphere inside a sheet-coated spherical enclosure, we certify reciprocity ($`\|S_2^T - P S_2 P\|_\infty = 5.91 \times 10^{-52}`$), strict passivity, equilibrium cancellation ($`9.19 \times 10^{-52}`$), mirror-symmetry cancellation ($`1.04 \times 10^{-53}`$), exact chirality sign flip ($`1.33 \times 10^{-51}`$), nonvanishing torque ($`\mathcal{J}(\omega) = -0.001517407470639647\ldots`$), and 8-digit asymptotic convergence to the closed-form thin-sheet dipole theorem.
5. **Single-Material Homogeneous Bulk Corrugated Enclosure (Section 5, Corollary 1):** To demonstrate that material inhomogeneity is *not* required, we solve Maxwell's 2D TM equations for a homogeneous isotropic passive cylinder inside a *single-material* homogeneous isotropic passive bulk enclosure bounded by the smooth $`C_2`$-symmetric chiral contour $`R_2(\phi) = R_2[1 + d_1\cos(2\phi) + d_2\sin(4\phi)]`$ using a well-conditioned Müller–Kress second-kind boundary integral equation ($`\operatorname{cond} = 10.8`$, reciprocity $`6.38 \times 10^{-14}`$), obtaining $`\mathcal{J}(\omega) = -1.17188574 \times 10^{-2}`$ ($`|\mathcal{J}/\mathcal{H}| = 4.06 \times 10^{-3}`$).

---

## 1. General Scattering-Matrix Theory and Breakdown of Reciprocity Cancellation

### 1.1 Exact 3D Vector Spherical Wave Basis, Passivity, and Reciprocity

We adopt the $e^{-i\omega t}$ time-harmonic convention in SI units ($`k_0 = \omega/c`$, $`Z_0 = \sqrt{\mu_0/\varepsilon_0}`$). Let $`Y_{lm}(\theta,\phi)`$ be the orthonormal Condon–Shortley scalar spherical harmonics ($`Y_{l,-m} = (-1)^m Y_{lm}^*`$). For $l \ge 1$ and $-l \le m \le l$, define the orthonormal tangent vector spherical harmonics (VSHs) on $S^2$:

$$
\mathbf{X}_{lm}(\hat{\mathbf{r}}) = \frac{-i}{\sqrt{l(l+1)}}(\mathbf{r}\times\nabla)Y_{lm}(\hat{\mathbf{r}}), \qquad
\mathbf{Z}_{lm}(\hat{\mathbf{r}}) = \hat{\mathbf{r}}\times\mathbf{X}_{lm}(\hat{\mathbf{r}}) = \frac{i}{\sqrt{l(l+1)}}\,r\nabla_\perp Y_{lm}(\hat{\mathbf{r}}).
$$

They satisfy $`\int_{S^2} \mathbf{X}_{lm}^* \cdot \mathbf{X}_{l'm'}\,d\Omega = \int_{S^2} \mathbf{Z}_{lm}^* \cdot \mathbf{Z}_{l'm'}\,d\Omega = \delta_{ll'}\delta_{mm'}`$, $`\int_{S^2} \mathbf{X}_{lm}^* \cdot \mathbf{Z}_{l'm'}\,d\Omega = 0`$, $`\mathbb{J}_z \mathbf{X}_{lm} = \hbar m \mathbf{X}_{lm}`$, $`\mathbb{J}_z \mathbf{Z}_{lm} = \hbar m \mathbf{Z}_{lm}`$, and the complex-conjugation identity

$$
\mathbf{X}_{lm}^* = (-1)^{m+1}\mathbf{X}_{l,-m}, \qquad \mathbf{Z}_{lm}^* = (-1)^{m+1}\mathbf{Z}_{l,-m}.
$$

For any spherical Bessel/Hankel function $`z_l \in \{j_l, h_l^{(1)}, h_l^{(2)}\}`$ and corresponding Riccati function $`\psi_l(x) = x z_l(x)`$ (writing $`\psi_l(x) = x j_l(x)`$, $`\xi_l^{(1)}(x) = x h_l^{(1)}(x)`$, $`\xi_l^{(2)}(x) = x h_l^{(2)}(x)`$, with exact Wronskians $`\psi_l \xi_l^{(1)'} - \psi_l' \xi_l^{(1)} = +i`$ and $`\xi_l^{(1)}\xi_l^{(2)'} - \xi_l^{(1)'}\xi_l^{(2)} = -2i`$), the magnetic ($`M`$, TE) and electric ($`N`$, TM) vector spherical waves in a homogeneous medium of refractive index $n = \sqrt{\varepsilon}$ ($`\mu = 1`$, $`k = n k_0`$) are

$$
\mathbf{M}_{lm}^{(z)}(\mathbf{r}) = z_l(kr)\,\mathbf{X}_{lm}(\hat{\mathbf{r}}), \qquad
\mathbf{N}_{lm}^{(z)}(\mathbf{r}) = \frac{1}{k}\nabla\times\mathbf{M}_{lm}^{(z)}(\mathbf{r}) = \frac{i\sqrt{l(l+1)}}{kr} z_l(kr)\,Y_{lm}(\hat{\mathbf{r}})\,\hat{\mathbf{r}} + \frac{\psi_l'(kr)}{kr}\,\mathbf{Z}_{lm}(\hat{\mathbf{r}}),
$$

obeying $`\nabla\times\mathbf{M}_{lm}^{(z)} = k\,\mathbf{N}_{lm}^{(z)}`$ and $`\nabla\times\mathbf{N}_{lm}^{(z)} = k\,\mathbf{M}_{lm}^{(z)}`$. Writing $`\mathbf{E} = \sum_{l,m}[a_{lm}^M \mathbf{M}_{lm}^{(z)} + a_{lm}^N \mathbf{N}_{lm}^{(z)}]`$, Faraday's law $`\mathbf{H} = (i\omega\mu_0)^{-1}\nabla\times\mathbf{E}`$ gives $`Z_0\mathbf{H} = -i n \sum_{l,m}[a_{lm}^M \mathbf{N}_{lm}^{(z)} + a_{lm}^N \mathbf{M}_{lm}^{(z)}]`$.

In the spherical vacuum gap $`R_1 < r < R_2`$ separating the rotor (Body 1, $`r \le R_1`$) from the optically thick enclosure (Body 2, $`r \ge R_2`$), any source-free Maxwell field admits two equivalent modal expansions labeled by multi-index $`\alpha = (P, l, m)`$ with $P \in \{M, N\}$:
1. **Incoming/outgoing ($`S`$-matrix) basis:** $`\mathbf{E} = \sum_\alpha [c_\alpha^{\text{in}} \mathbf{F}_\alpha^{(h_2)} + c_\alpha^{\text{out}} \mathbf{F}_\alpha^{(h_1)}]`$, where Body 1 scatters incoming waves to outgoing waves via $`c^{\text{out}} = S_1 c^{\text{in}}`$ and Body 2 scatters outgoing waves back into incoming waves via $`c^{\text{in}} = S_2 c^{\text{out}}`$.
2. **Regular/outgoing ($`T`$-matrix) basis:** $`\mathbf{E} = \sum_\alpha [a_\alpha \mathbf{F}_\alpha^{(j)} + b_\alpha \mathbf{F}_\alpha^{(h_1)}]`$, where $`b = T_1 a`$ and $`a = T_2 b`$. Since $`j_l = \frac{1}{2}(h_l^{(1)} + h_l^{(2)})`$, the exact algebraic dictionary is

$$
S_1 = I + 2 T_1, \qquad S_2 = \frac{1}{2} T_2 \left(I + \frac{1}{2} T_2\right)^{-1} \iff T_2 = 2 S_2 (I - S_2)^{-1}.
$$

Direct evaluation of the outward radial Poynting flux $`\frac{1}{2}\operatorname{Re}\oint_{r} (\mathbf{E}\times\mathbf{H}^*)\cdot\hat{\mathbf{r}}\,r^2 d\Omega`$ and axial Maxwell stress-tensor torque $`\frac{1}{2}\operatorname{Re}\oint_{r} r\sin\theta (\varepsilon_0 E_r E_\phi^* + \mu_0 H_r H_\phi^*)\,r^2 d\Omega`$ in the $`(h_2, h_1)`$ basis shows that every radial dependence drops out identically via the Wronskian $`\xi_l^{(1)}\xi_l^{(2)'} - \xi_l^{(1)'}\xi_l^{(2)} = -2i`$, giving exact inward energy and $`z`$-angular-momentum fluxes onto Body 1:

$$
P_{\text{in}} = \frac{1}{2 k_0^2 Z_0} \sum_\alpha \left(|c_\alpha^{\text{in}}|^2 - |c_\alpha^{\text{out}}|^2\right), \qquad
\tau_z = \frac{1}{2\omega k_0^2 Z_0} \sum_\alpha m_\alpha \left(|c_\alpha^{\text{in}}|^2 - |c_\alpha^{\text{out}}|^2\right).
$$

Passivity of Body 1 and Body 2 is therefore equivalent to the matrix inequalities

$$
S_1^\dagger S_1 \preceq I, \qquad S_2^\dagger S_2 \preceq I,
$$

or equivalently $`A_1 \equiv \frac{1}{4}(I - S_1^\dagger S_1) = -\left(\frac{T_1 + T_1^\dagger}{2} + T_1^\dagger T_1\right) \succeq 0`$ and $`R_2 \equiv (I - S_2)^{-1}(I - S_2 S_2^\dagger)(I - S_2^\dagger)^{-1} = I + \frac{T_2 + T_2^\dagger}{2} \succeq 0`$.

Applying Lorentz reciprocity $`\oint_{r} (\mathbf{E}^{(1)}\times\mathbf{H}^{(2)} - \mathbf{E}^{(2)}\times\mathbf{H}^{(1)})\cdot\hat{\mathbf{r}}\,dA = 0`$ to any two sourceless solutions in the vacuum gap—using $`\int_{S^2} (\mathbf{X}_{lm}\times\mathbf{Z}_{l'm'})\cdot\hat{\mathbf{r}}\,d\Omega = (-1)^{m+1}\delta_{ll'}\delta_{m,-m'}`$ and $`\int_{S^2} (\mathbf{Z}_{lm}\times\mathbf{X}_{l'm'})\cdot\hat{\mathbf{r}}\,d\Omega = -(-1)^{m+1}\delta_{ll'}\delta_{m,-m'}`$—yields the exact 3D Lorentz reciprocity law for both polarizations $M$ and $N$:

$$
S_i^T = P S_i P, \qquad T_i^T = P T_i P \qquad (i \in \{1, 2\}),
\qquad P_{(P,l,m),(P',l',m')} = (-1)^m \delta_{P,P'}\delta_{l,l'}\delta_{m,-m'}.
$$

Notice $P^T = P$, $P^2 = I$, and $`P L_z P = -L_z`$, where $`L_z = \operatorname{diag}(m_\alpha)`$.

### 1.2 Exact Fluctuational Heat Transfer and Torque Formulas

Because Body 2 is optically thick (all exterior fields decay exponentially to zero as $`r \to \infty`$), the external environment makes zero contribution inside the vacuum gap. In the empty cavity at uniform temperature $`T_2`$ (with Body 1 absent), global thermal equilibrium holds and the Rytov fluctuation-dissipation theorem (`arXiv:1207.0374` Sec. III; `arXiv:2608.24967` Sec. II A, II C, Eq. (7)) dictates that the thermal field $`c_2^{\text{emit}}`$ emitted into incoming waves by Body 2 has covariance proportional to $`I - S_2 S_2^\dagger`$ (equivalently $`R_2 = I + \frac{T_2 + T_2^\dagger}{2} = \operatorname{Im}\mathbb{G}_2`$ in the regular-wave basis). With Body 1 present, multiple scattering solves $`c^{\text{in}} = c_2^{\text{emit}} + S_2 S_1 c^{\text{in}} \implies c^{\text{in}} = W c_2^{\text{emit}}`$, where $`W = (I - S_2 S_1)^{-1}`$.

Fixing the overall quantum normalization directly from the blackbody limit ($`S_1 = S_2 = 0`$, where each propagating channel carries unit Landauer transmission $`\int_0^\infty \frac{d\omega}{2\pi}\hbar\omega[\nu_{\beta_2}(\omega) - \nu_{\beta_1}(\omega)]`$, reproducing the exact Stefan–Boltzmann law $`4\pi R_1^2 \sigma_{\text{SB}}(T_2^4 - T_1^4)`$ for $`k_0 R_1 \gg 1`$) and matching `arXiv:2608.24967` Sec. II D, Eqs. (9)–(10) (where the factor $4$ absorbs $`A_1 = \frac{1}{4}(I - S_1^\dagger S_1)`$), the net radiative heat transfer $`H^{(1)}`$ and steady axial torque $`\tau_z^{(1)}`$ acting on an axisymmetric Body 1 ($`[L_z, S_1] = 0`$) are

$$
H^{(1)}(T_1, T_2) = \int_0^\infty \frac{d\omega}{2\pi}\,\hbar\omega\left[\nu_{\beta_2}(\omega) - \nu_{\beta_1}(\omega)\right]\mathcal{H}(\omega), \qquad
\tau_z^{(1)}(T_1, T_2) = \int_0^\infty \frac{d\omega}{2\pi}\,\hbar\left[\nu_{\beta_2}(\omega) - \nu_{\beta_1}(\omega)\right]\mathcal{J}(\omega),
$$

where $`\nu_\beta(\omega) = (e^{\hbar\omega\beta} - 1)^{-1}`$, $`\beta_i = (k_B T_i)^{-1}`$, and the dimensionless spectral heat and angular-momentum flux densities are

$$
\mathcal{H}(\omega) = \operatorname{Tr}\!\left[(I - S_1^\dagger S_1)\,W\,(I - S_2 S_2^\dagger)\,W^\dagger\right] = 4\operatorname{Tr}\!\left[A_1 (I - T_2 T_1)^{-1} R_2 (I - T_1^\dagger T_2^\dagger)^{-1}\right] \ge 0,
$$

$$
\mathcal{J}(\omega) = \operatorname{Tr}\!\left[L_z (I - S_1^\dagger S_1)\,W\,(I - S_2 S_2^\dagger)\,W^\dagger\right] = 4\operatorname{Tr}\!\left[L_z A_1 (I - T_2 T_1)^{-1} R_2 (I - T_1^\dagger T_2^\dagger)^{-1}\right].
$$

(For an axisymmetric Body 1, $`\tau_z^{(1)} = -\tau_z^{(2)}`$ by angular-momentum conservation in the vacuum gap, and $`|\mathcal{J}(\omega)| \le L_{\text{eff}}\mathcal{H}(\omega)`$ in agreement with `arXiv:2608.24967` Sec. II D, Eq. (12).)

### 1.3 Proposition 1 (All-Orders Equilibrium and Zero-Point Cancellation)

**Proposition 1.** *For any passive axisymmetric rotor ($`[L_z, S_1] = 0`$) and any passive optically thick enclosure ($`S_2`$, not necessarily axisymmetric or reciprocal), the self-torque spectral density $`\mathcal{J}_1^{(1)}(\omega)`$ induced by thermal fluctuations originating in Body 1 satisfies*

$$
\mathcal{J}_1^{(1)}(\omega) + \mathcal{J}_2^{(1)}(\omega) \equiv 0 \qquad \forall\,\omega > 0.
$$

*Consequently, both the zero-point Casimir torque ($`\tau_{z,0}^{(1)}`$) and the thermal equilibrium torque ($`T_1 = T_2`$) vanish identically at every frequency.*

**Proof.** Fluctuations emitted by Body 1 ($`c_1^{\text{emit}}`$ with covariance $`I - S_1 S_1^\dagger`$) satisfy $`c^{\text{out}} = c_1^{\text{emit}} + S_1 c^{\text{in}}`$ and $`c^{\text{in}} = S_2 c^{\text{out}}`$, yielding $`c^{\text{out}} = \tilde{W} c_1^{\text{emit}}`$ and $`c^{\text{in}} = W S_2 c_1^{\text{emit}}`$, where $`\tilde{W} = (I - S_1 S_2)^{-1}`$. Summing the incoming-wave covariances from Body 2 and Body 1 at equal Bose occupation gives

$$
\langle c^{\text{in}} c^{\text{in}\dagger}\rangle_{\text{eq}} = W(I - S_2 S_2^\dagger)W^\dagger + W S_2 (I - S_1 S_1^\dagger) S_2^\dagger W^\dagger = W(I - X X^\dagger)W^\dagger = W + W^\dagger - I,
$$

where $`X = S_2 S_1`$ and we used $`I - X X^\dagger = (I - X) + (I - X^\dagger) - (I - X)(I - X^\dagger)`$. Similarly, using $`S_1 W = \tilde{W} S_1`$,

$$
\langle c^{\text{out}} c^{\text{out}\dagger}\rangle_{\text{eq}} = \tilde{W}(I - S_1 S_2 S_2^\dagger S_1^\dagger)\tilde{W}^\dagger = \tilde{W} + \tilde{W}^\dagger - I.
$$

Hence $`\mathcal{J}_1^{(1)}(\omega) + \mathcal{J}_2^{(1)}(\omega) = \operatorname{Tr}[L_z(W + W^\dagger - \tilde{W} - \tilde{W}^\dagger)]`$. Because $`W - I = S_2 \tilde{W} S_1`$, $`\tilde{W} - I = S_1 S_2 \tilde{W}`$, and $`[L_z, S_1] = 0`$, cyclicity of the trace gives

$$
\operatorname{Tr}[L_z(W - I)] = \operatorname{Tr}[L_z S_2 \tilde{W} S_1] = \operatorname{Tr}[S_1 L_z S_2 \tilde{W}] = \operatorname{Tr}[L_z S_1 S_2 \tilde{W}] = \operatorname{Tr}[L_z(\tilde{W} - I)].
$$

Taking the Hermitian adjoint also yields $`\operatorname{Tr}[L_z W^\dagger] = \operatorname{Tr}[L_z \tilde{W}^\dagger]`$, proving $`\mathcal{J}_1^{(1)}(\omega) + \mathcal{J}_2^{(1)}(\omega) \equiv 0`$. $\square$

### 1.4 Proposition 2: Why Reciprocity Cancels for Axisymmetric Enclosures, Yet Fails When $`[L_z, S_2] \neq 0`$

1. **Two axisymmetric reciprocal bodies (`arXiv:2608.24967` Sec. II E):** If $`[L_z, S_2] = 0`$, then $`S_2`$ is block-diagonal in $m$, so Lorentz reciprocity $`S_2^T = P S_2 P`$ implies $`S_2(-m) = S_2(m)^T`$ and $`S_1(-m) = S_1(m)^T`$. Taking the transpose inside each $`m`$-block shows $`h_{-m} = h_m^* = h_m`$, forcing $`\mathcal{J}(\omega) = \sum_m m h_m = 0`$.
2. **Non-axisymmetric reciprocal enclosure ($`[L_z, S_2] \neq 0`$):** Reciprocity $`S_2^T = P S_2 P`$ only implies

$$
(S_2)_{-n,-m} = (-1)^{m+n} (S_2)_{mn} \implies |(S_2)_{-n,-m}|^2 = |(S_2)_{mn}|^2.
$$

It does **not** enforce $`|(S_2)_{mn}| = |(S_2)_{nm}|`$ when $m \neq n$! This is seen most transparently in two limiting regimes:
   - **Blackbody-rotor limit ($`S_1 = 0`$):** Setting $`S_1 = 0`$ in $`\mathcal{J}(\omega)`$ immediately yields

     ```math
     \mathcal{J}(\omega)\Big|_{S_1=0} = \operatorname{Tr}\!\left[L_z (I - S_2 S_2^\dagger)\right] = -\sum_{m,n} m |(S_2)_{mn}|^2 = -\frac{1}{4}\sum_{m,n}(m - n)\left(|(S_2)_{mn}|^2 - |(S_2)_{nm}|^2\right),
     ```

     where we averaged over $`(m,n) \mapsto (-n,-m)`$ using $`|(S_2)_{-n,-m}|^2 = |(S_2)_{mn}|^2`$ and then antisymmetrized in $`(m,n)`$. Notice that for the dipole spin-flip transitions $`(m,n) = (+1,-1)`$ vs $`(-1,+1)`$, reciprocity maps $`(+1,-1) \mapsto (+1,-1)`$ onto *itself* and $`(-1,+1) \mapsto (-1,+1)`$ onto *itself*, imposing **zero constraint** between $`|(S_2)_{+1,-1}|`$ and $`|(S_2)_{-1,+1}|`$.
   - **Weak-scattering / small-rotor limit (multiple-scattering requirement):** Expanding $`\mathcal{J}(\omega) = 4\operatorname{Tr}[L_z A_1 (I - T_2 T_1)^{-1} R_2 (I - T_1^\dagger T_2^\dagger)^{-1}]`$ in powers of $`T_1`$:
     - At first Born order $`O(T_1)`$: $`\mathcal{J}^{(1)} = 4\operatorname{Tr}[L_z A_1 R_2] = 0`$ identically, because $`R_2^T = P R_2 P`$ and $`R_2^\dagger = R_2`$ force $`(R_2)_{-m,-m} = (R_2)_{mm}`$. Physically, the empty reciprocal cavity is in global thermal equilibrium at $`T_2`$, so its unperturbed thermal field carries zero net angular-momentum density.
     - At second order $`O(T_1^2)`$ (reabsorption / self-shadowing): expanding $`(I - T_2 T_1)^{-1} = I + T_2 T_1 + \cdots`$ yields a **nonzero** commutator term between the Hermitian and anti-Hermitian parts of $`T_2`$ (equivalently, between the reactive part $`\operatorname{Re}\mathbb{G}_2`$ and dissipative part $`\operatorname{Im}\mathbb{G}_2`$ of the cavity Green's function), as derived explicitly in Section 2.
3. **Physical picture (geometrical-optics self-shadowing):** In a cold ($`T_1 = 0`$) axisymmetric absorbing rotor inside a hot ($`T_2 > 0`$) partially reflecting chiral cavity (such as a sawtooth/ratchet wall), a ray arriving at the rotor with impact parameter $+b$ traced backwards reflects off a tilted wall facet *back onto the cold rotor*, terminating in the cold rotor's shadow with reduced radiance $`I(+b) = [1 - R(\theta_+)] I_{\text{BB}}(T_2) < I_{\text{BB}}(T_2)`$. By contrast, the opposite impact parameter $-b$ traces backwards into a steep/trapping groove that undergoes multiple wall reflections before ever returning to the rotor, arriving with near-blackbody radiance $`I(-b) \approx I_{\text{BB}}(T_2)`$. The resulting azimuthal radiance imbalance $`I(+b) \neq I(-b)`$ drives a steady torque whenever $`T_1 \neq T_2`$.
4. **Necessary conditions for $`\tau_z^{(1)} \neq 0`$:** From $`\mathcal{J}(\omega)`$ directly: (i) $`T_1 \neq T_2`$; (ii) nonzero absorption in both bodies ($`S_1^\dagger S_1 \neq I`$ and $`S_2^\dagger S_2 \neq I`$); (iii) nonzero reflection by the enclosure ($`S_2 \neq 0`$, since a perfect blackbody cavity $`S_2 = 0`$ gives $`\mathcal{J} = \operatorname{Tr}[L_z(I - S_1^\dagger S_1)] = 0`$); and (iv) broken axial symmetry, broken mirror symmetry across every plane containing the $`z`$-axis ($`\phi \mapsto 2\phi_0 - \phi`$), and broken $`C_2`$ rotational symmetry about every axis perpendicular to $\hat{\mathbf{z}}$.

---

## 2. Theorem 1: Purely Analytical 3D Proof for a Finite Sphere in a Causal Bulk Chiral Enclosure

### 2.1 Explicit 3D Geometry and Causal Passive Reciprocal Constitutive Response

Consider the following finite 3D electromagnetic system in spherical coordinates $`(r, \theta, \phi)`$ ($`\mu_1 = \mu_2 = 1`$ everywhere):

- **Rotor (Body 1, $`r \le R_1`$, temperature $`T_1`$):** A homogeneous, isotropic, passive, Lorentz-reciprocal dielectric sphere of radius $`R_1 > 0`$ with causal Drude–Lorentz permittivity

  ```math
  \varepsilon_1(\omega) = 1 + \frac{\omega_{p1}^2}{\omega_{01}^2 - \omega^2 - i\gamma_1\omega}, \qquad \omega_{p1}, \omega_{01}, \gamma_1 > 0.
  ```

  Its response is manifestly $`SO(3)`$-invariant, hence axisymmetric about the $`z`$-axis, with $`\operatorname{Im}\varepsilon_1(\omega) > 0`$ for all $`\omega > 0`$.
- **Vacuum gap ($`R_1 < r < R_2`$):** Concentric vacuum shell of width $`R_2 - R_1 > 0`$.
- **Optically thick enclosure (Body 2, $`r \ge R_2`$, temperature $`T_2 \neq T_1`$):** A single connected semi-infinite 3D bulk medium occupying $`r \ge R_2`$ with smooth, local, isotropic, Lorentz-reciprocal ($`\boldsymbol{\varepsilon}_2 = \varepsilon_2 \mathbb{I} = \boldsymbol{\varepsilon}_2^T`$) permittivity

  ```math
  \varepsilon_2(\theta, \phi; \omega) = 1 + w_A(\theta, \phi)\,\chi_A(\omega) + w_B(\theta, \phi)\,\chi_B(\omega),
  ```

  where the smooth angular weight profiles on $S^2$ (with modulation depth $`0 < \delta < 1`$) are

  ```math
  w_A(\theta, \phi) = \frac{1}{2}\left[1 + \delta \sin^2\theta \cos(2\phi)\right] = \frac{1}{2}\left(1 + \delta \frac{x^2 - y^2}{r^2}\right) \ge \frac{1-\delta}{2} > 0,
  ```

  ```math
  w_B(\theta, \phi) = \frac{1}{2}\left[1 + \delta \sin^2\theta \sin(2\phi)\right] = \frac{1}{2}\left(1 + \delta \frac{2xy}{r^2}\right) \ge \frac{1-\delta}{2} > 0,
  ```

  and $`\chi_A(\omega), \chi_B(\omega)`$ are two causal passive Lorentz susceptibilities with **equal damping $`\gamma > 0`$** and **unequal resonance frequencies $`\omega_{0A} > \omega_{0B} > 0`$**:

  ```math
  \chi_A(\omega) = \frac{\omega_{pA}^2}{\omega_{0A}^2 - \omega^2 - i\gamma\omega}, \qquad
  \chi_B(\omega) = \frac{\omega_{pB}^2}{\omega_{0B}^2 - \omega^2 - i\gamma\omega} \qquad (\omega_{pA}, \omega_{pB} > 0).
  ```

Write $`\varepsilon_2(\theta,\phi;\omega) = \bar{\varepsilon}(\omega) + \delta_c(\omega)\sin^2\theta\cos(2\phi) + \delta_s(\omega)\sin^2\theta\sin(2\phi)`$, where

$$
\bar{\varepsilon}(\omega) = 1 + \frac{1}{2}\left[\chi_A(\omega) + \chi_B(\omega)\right], \qquad
\delta_c(\omega) = \frac{\delta}{2}\chi_A(\omega), \qquad
\delta_s(\omega) = \frac{\delta}{2}\chi_B(\omega).
$$

**Verification of all physical requirements:**
1. *Causality & Reality:* $`\varepsilon_1(\omega)`$ and $`\varepsilon_2(\theta,\phi;\omega)`$ are analytic in the upper half-plane $`\operatorname{Im}\omega > 0`$, satisfy $`\varepsilon(-\omega^*) = \varepsilon(\omega)^*`$, and obey the Kramers–Kronig relations.
2. *Strict Passivity:* Since $`w_A, w_B \ge (1-\delta)/2 > 0`$ everywhere on $S^2$ and $`\operatorname{Im}\chi_{A,B}(\omega) > 0`$ for every $`\omega > 0`$, we have $`\operatorname{Im}\varepsilon_2(\theta,\phi;\omega) > 0`$ at every point $`r \ge R_2`$ and every $`\omega > 0`$.
3. *Optical Thickness:* Because $`\operatorname{Im}\varepsilon_2(\theta,\phi;\omega)`$ is strictly bounded below by $`\frac{1-\delta}{2}(\operatorname{Im}\chi_A + \operatorname{Im}\chi_B) > 0`$ throughout the semi-infinite domain $`r \ge R_2`$, all fields decay exponentially as $r \to \infty$, so Body 2 is strictly optically thick at every $`\omega > 0`$.
4. *Pure Axial Torque via Exact $`C_{2h}`$ Symmetry:* $`\varepsilon_2(\theta,\phi;\omega)`$ is invariant under both $180^\circ$ rotation about the $`z`$-axis ($`\phi \mapsto \phi + \pi`$) and equatorial reflection ($`z \mapsto -z`$). Consequently, $`(F_x, F_y) = (-F_x, -F_y) = \mathbf{0}`$, $`F_z = -F_z = 0`$, and $`(\tau_x, \tau_y) = (-\tau_x, -\tau_y) = \mathbf{0}`$ identically: the **only** nonvanishing component of the 6-component radiative wrench on Body 1 is the axial torque $`\tau_z^{(1)}`$. Meanwhile, because $`\omega_{0A} \neq \omega_{0B}`$, $`w_A`$ (mirror planes $`\phi_0 \in \{0, \frac{\pi}{2}\}`$) and $`w_B`$ (mirror planes $`\phi_0 \in \{\frac{\pi}{4}, \frac{3\pi}{4}\}`$) share **no** common mirror plane containing the $`z`$-axis.

### 2.2 Exact Closed-Form Retarded and Quasistatic Asymptotic Theorem

**Theorem 1 (Exact 3D Analytical Nonzero Torque Theorem).** *For the finite 3D sphere-in-bulk-enclosure system of Section 2.1:*

1. *(Small-rotor all-orders cavity dipole formula)* For any fixed $`\delta \in (0,1)`$ and $`\omega > 0`$, as $`x_1 = k_0 R_1 \to 0`$,

   ```math
   \mathcal{J}(\omega) = -\frac{16}{9} x_1^6 \left(\operatorname{Im}\frac{\varepsilon_1(\omega) - 1}{\varepsilon_1(\omega) + 2}\right)^2 \left(\left|(\tilde{T}_2)_{(N,1,+1),(N,1,-1)}\right|^2 - \left|(\tilde{T}_2)_{(N,1,-1),(N,1,+1)}\right|^2\right) + O(x_1^8),
   ```

   where $`\tilde{T}_2`$ is the $3\times 3$ electric-dipole $`(N, l=1)`$ block of the exact cavity T-matrix $`T_2`$.
2. *(Exact closed-form bulk perturbation formula)* Expanding further in $\delta \to 0$,

   ```math
   \mathcal{J}(\omega) = -\frac{16}{9} (k_0 R_1)^6 \left(\operatorname{Im}\frac{\varepsilon_1(\omega) - 1}{\varepsilon_1(\omega) + 2}\right)^2 \left|C_{\text{bulk}}(\omega)\right|^2 \operatorname{Im}\!\left(\delta_c(\omega)^* \delta_s(\omega)\right) + O\!\left(x_1^6 \delta^3,\; x_1^8 \delta^2\right),
   ```

   where $`\bar{n}(\omega) = \sqrt{\bar{\varepsilon}(\omega)}`$ ($`\operatorname{Im}\bar{n} > 0`$), $`x_2 = k_0 R_2`$, $`\bar{y}_2 = \bar{n} x_2`$, and

   ```math
   C_{\text{bulk}}(\omega) = \frac{i}{\bar{n}^3}\left(t_{N,1}^{(0)}(\omega)\right)^2 I(\bar{y}_2), \qquad
   t_{N,1}^{(0)}(\omega) = \frac{i \bar{n}}{\psi_1(x_2)\,\xi_1^{(1)'}(\bar{y}_2) - \bar{n}\,\psi_1'(x_2)\,\xi_1^{(1)}(\bar{y}_2)},
   ```

   ```math
   I(y) = \frac{8i y^3 E_1(-2iy) + \left(-i y^3 + 6 y^2 - 4i y + 2\right)e^{2iy}}{5 y^3}, \qquad E_1(z) = \int_z^\infty \frac{e^{-s}}{s}\,ds.
   ```

   In the quasistatic (near-field) limit $`x_2 = k_0 R_2 \to 0`$, this reduces to the purely rational expression

   ```math
   \mathcal{J}^{\text{QS}}(\omega) = -\frac{576}{25} \left(\frac{R_1}{R_2}\right)^6 \left(\operatorname{Im}\frac{\varepsilon_1(\omega)-1}{\varepsilon_1(\omega)+2}\right)^2 \frac{\operatorname{Im}\!\left(\delta_c(\omega)^* \delta_s(\omega)\right)}{\left|2\bar{\varepsilon}(\omega) + 1\right|^4}.
   ```

3. *(Strict uniform sign and nonvanishing frequency-integrated torque)* Because $`\gamma_A = \gamma_B = \gamma > 0`$ and $`\omega_{0A} > \omega_{0B} > 0`$,

   ```math
   \operatorname{Im}\!\left(\delta_c(\omega)^* \delta_s(\omega)\right) = \frac{\delta^2}{4}\,\frac{\omega_{pA}^2\omega_{pB}^2\,\gamma\omega\,(\omega_{0A}^2 - \omega_{0B}^2)}{\left[(\omega_{0A}^2 - \omega^2)^2 + \gamma^2\omega^2\right]\left[(\omega_{0B}^2 - \omega^2)^2 + \gamma^2\omega^2\right]} > 0 \qquad \forall\,\omega \in (0, \infty).
   ```

   Consequently, for every pair of unequal temperatures $`T_1 \neq T_2`$, taking $\delta$ and $`R_1`$ sufficiently small yields a **strictly nonzero frequency-integrated steady axial torque**

   ```math
   \operatorname{sgn}\!\left(\tau_z^{(1)}(T_1, T_2)\right) = -\operatorname{sgn}(T_2 - T_1) \neq 0.
   ```

### 2.3 Proof of Theorem 1

**Step 1 (Small-sphere dipole expansion to $`O(x_1^6)`$):**
For the homogeneous isotropic sphere of radius $`R_1`$, the Mie T-matrix $`T_1 = \operatorname{diag}(t_{1,P,l})`$ satisfies $`t_{1,N,1} = \frac{2i}{3} x_1^3 \frac{\varepsilon_1 - 1}{\varepsilon_1 + 2} + O(x_1^5) \equiv u + i v`$ (with $`u = -\frac{2}{3}x_1^3 \operatorname{Im}\frac{\varepsilon_1 - 1}{\varepsilon_1 + 2} < 0`$), while $`t_{1,M,1} = O(x_1^5)`$ and $`t_{1,P,l} = O(x_1^{2l+1})`$ for $l \ge 2$. Thus $`A_{1,N,1} = -u + O(x_1^6)`$, and in $`\mathcal{J}(\omega) = 4\operatorname{Tr}[L_z A_1 (I - T_2 T_1)^{-1} R_2 (I - T_1^\dagger T_2^\dagger)^{-1}]`$:
- The $`O(x_1^3)`$ term $`4\operatorname{Tr}[L_z A_1 R_2]`$ vanishes identically by reciprocity ($`R_2^T = P R_2 P`$, $`R_2^\dagger = R_2 \implies (R_2)_{-m,-m} = (R_2)_{mm}`$).
- At $`O(x_1^6)`$, both $`A_1`$ and $`T_1`$ must act within the 3-dimensional electric-dipole subspace $`(N, l=1, m \in \{+1, 0, -1\})`$, where $`T_1 = t I_3`$ and $`A_1 = (-u) I_3`$. Writing the $3\times 3$ block $`\tilde{T}_2 = H + i K`$ with $`H = (\tilde{T}_2 + \tilde{T}_2^\dagger)/2`$, $`K = (\tilde{T}_2 - \tilde{T}_2^\dagger)/(2i)`$, and $`\tilde{R}_2 = I_3 + H`$:

  ```math
  \mathcal{J}^{(6)}(\omega) = 4(-u)\operatorname{Tr}_{3\times 3}\!\left[L_z\left(t\tilde{T}_2 \tilde{R}_2 + t^*\tilde{R}_2\tilde{T}_2^\dagger\right)\right] = -4 i u^2 \operatorname{Tr}_{3\times 3}\!\left(L_z [K, H]\right) = -2 u^2 \operatorname{Tr}_{3\times 3}\!\left(L_z [\tilde{T}_2, \tilde{T}_2^\dagger]\right),
  ```

  because all $H + H^2$ and $`v(K + KH + HK)`$ terms satisfy $`P M P = M^*`$ and have $`m`$-even diagonals (verified symbolically in `verify_all.py`, Pass 1.1c). By reciprocity $`\tilde{T}_2^T = P_3 \tilde{T}_2 P_3`$, the general $3\times 3$ reciprocal dipole matrix in basis $`(+1, 0, -1)`$ has the form

  ```math
  \tilde{T}_2 = \begin{pmatrix} a & b & c \\ d & e & -b \\ g & -d & a \end{pmatrix}
  \implies \operatorname{Tr}_{3\times 3}\!\left(L_z [\tilde{T}_2, \tilde{T}_2^\dagger]\right) = 2\left(|c|^2 - |g|^2 + |b|^2 - |d|^2\right)
  ```

  (Pass 1.1b). By exact $`C_2`$ symmetry ($`\Delta m \equiv 0 \pmod 2`$), $b = d = 0$, leaving

  ```math
  \mathcal{J}^{(6)}(\omega) = -4 u^2 \left(|c|^2 - |g|^2\right) = -\frac{16}{9} x_1^6 \left(\operatorname{Im}\frac{\varepsilon_1 - 1}{\varepsilon_1 + 2}\right)^2 \left(\left|(\tilde{T}_2)_{+1,-1}\right|^2 - \left|(\tilde{T}_2)_{-1,+1}\right|^2\right).
  ```

**Step 2 (Exact reciprocity-Born evaluation of $`(\tilde{T}_2)_{\pm 1, \mp 1}`$ to $`O(\delta)`$):**
For the unperturbed ($`\delta = 0`$) uniform exterior medium $\bar{\varepsilon}$ ($`r \ge R_2`$), an outgoing $`(N,1,m)`$ wave $`\mathbf{N}_{1,m}^{(h_1)}(k_0 \mathbf{r})`$ excites a reflected wave $`T_{2,N,1}^{(0)} \mathbf{N}_{1,m}^{(j)}(k_0 \mathbf{r})`$ in $`r < R_2`$ and a transmitted wave $`t_{N,1}^{(0)} \mathbf{N}_{1,m}^{(h_1)}(\bar{k}\mathbf{r})`$ in $`r \ge R_2`$ ($`\bar{k} = \bar{n} k_0`$). Matching tangential $`\mathbf{E}_\parallel`$ and $`\mathbf{H}_\parallel`$ at $`r = R_2`$ gives

$$
\xi_1^{(1)'}(x_2) + T_{2,N,1}^{(0)}\psi_1'(x_2) = \frac{t_{N,1}^{(0)}}{\bar{n}}\xi_1^{(1)'}(\bar{y}_2), \qquad
\xi_1^{(1)}(x_2) + T_{2,N,1}^{(0)}\psi_1(x_2) = t_{N,1}^{(0)}\xi_1^{(1)}(\bar{y}_2).
$$

Eliminating $`T_{2,N,1}^{(0)}`$ via the Wronskian $`\psi_1(x_2)\xi_1^{(1)'}(x_2) - \psi_1'(x_2)\xi_1^{(1)}(x_2) = +i`$ yields

$$
t_{N,1}^{(0)} = \frac{i \bar{n}}{\psi_1(x_2)\xi_1^{(1)'}(\bar{y}_2) - \bar{n}\psi_1'(x_2)\xi_1^{(1)}(\bar{y}_2)}.
$$

Now let $`(\mathbf{E}^{(a)}, \mathbf{H}^{(a)})`$ be the unperturbed ($`\delta = 0`$) solution for incident $`\mathbf{N}_{1,-1}^{(h_1)}`$, and let $`(\mathbf{E}^{(b)}, \mathbf{H}^{(b)})`$ be the perturbed solution for incident $`\mathbf{N}_{1,-1}^{(h_1)}`$. Since $`\nabla\cdot(\mathbf{E}^{(a)}\times\mathbf{H}^{(b)} - \mathbf{E}^{(b)}\times\mathbf{H}^{(a)}) = i\omega\varepsilon_0\,\delta\varepsilon(\mathbf{r})\,\mathbf{E}^{(a)}\cdot\mathbf{E}^{(b)}`$ for $`r \ge R_2`$ and all fields decay exponentially as $r \to \infty$, applying the divergence theorem over $`r > r_0`$ ($`r_0 < R_2`$) yields, to first order in $`\delta\varepsilon = \frac{\delta_c - i\delta_s}{2}\sin^2\theta e^{+2i\phi} + \frac{\delta_c + i\delta_s}{2}\sin^2\theta e^{-2i\phi}`$:
- Left-hand side (surface integral on $`r = r_0`$, using $`\int_{S^2}(\mathbf{Z}_{1,-1}\times\mathbf{X}_{1,+1})\cdot\hat{\mathbf{r}}\,d\Omega = -1`$ and $`\psi_1\xi_1^{(1)'} - \psi_1'\xi_1^{(1)} = +i`$):

  ```math
  \oint_{r = r_0} \left(\mathbf{E}^{(a)}\times\mathbf{H}^{(b)} - \mathbf{E}^{(b)}\times\mathbf{H}^{(a)}\right)\cdot\hat{\mathbf{r}}\,dA = -\frac{1}{Z_0 k_0^2}\,(\tilde{T}_2)_{+1,-1}.
  ```

- Right-hand side (volume integral over $`r \ge R_2`$): using $`\mathbf{Z}_{1,-1} = +\mathbf{Z}_{1,+1}^*`$, exact angular integration on $S^2$ (verified symbolically in Pass 1.2) gives

  ```math
  \int_{S^2} (\mathbf{Z}_{1,-1}\cdot\mathbf{Z}_{1,-1})\sin^2\theta e^{+2i\phi}\,d\Omega = +\frac{2}{5}, \qquad
  \int_{S^2} (i\sqrt{2} Y_{1,-1})^2\sin^2\theta e^{+2i\phi}\,d\Omega = -\frac{8}{5}.
  ```

  Substituting $`\mathbf{N}_{1,-1}^{(h_1)}(\bar{k}\mathbf{r}) = \frac{i\sqrt{2}}{\bar{k}r} h_1^{(1)}(\bar{k}r) Y_{1,-1}\hat{\mathbf{r}} + \frac{\xi_1^{(1)'}(\bar{k}r)}{\bar{k}r}\mathbf{Z}_{1,-1}`$ and changing variable to $y = \bar{k} r$ gives

  ```math
  \int_{r \ge R_2} \left(\mathbf{N}_{1,-1}^{(h_1)}(\bar{k}\mathbf{r})\cdot\mathbf{N}_{1,-1}^{(h_1)}(\bar{k}\mathbf{r})\right)\sin^2\theta e^{+2i\phi}\,d^3r = \frac{1}{\bar{k}^3} \int_{\bar{y}_2}^{\infty} \left[-\frac{8}{5}\left(\frac{\xi_1^{(1)}(y)}{y}\right)^2 + \frac{2}{5}\left(\xi_1^{(1)'}(y)\right)^2\right] dy = \frac{I(\bar{y}_2)}{\bar{n}^3 k_0^3}.
  ```

  With the elementary $l=1$ Riccati–Hankel function $`\xi_1^{(1)}(y) = -e^{iy}(1 + i/y)`$, repeated integration by parts evaluates the radial integral in closed form (verified by symbolic differentiation in Pass 1.3a):

  ```math
  I(y) = \frac{8i y^3 E_1(-2iy) + \left(-i y^3 + 6 y^2 - 4i y + 2\right)e^{2iy}}{5 y^3}.
  ```

Equating both sides gives $`(\tilde{T}_2)_{+1,-1} = C_{\text{bulk}}(\omega)\frac{\delta_c - i\delta_s}{2} + O(\delta^2)`$ and identically $`(\tilde{T}_2)_{-1,+1} = C_{\text{bulk}}(\omega)\frac{\delta_c + i\delta_s}{2} + O(\delta^2)`$. Since $`\left|\frac{\delta_c - i\delta_s}{2}\right|^2 - \left|\frac{\delta_c + i\delta_s}{2}\right|^2 = \operatorname{Im}(\delta_c^* \delta_s)`$, inserting these into Step 1 yields Part 2 of Theorem 1.

**Step 3 (Quasistatic limit $`x_2 \to 0`$):**
Using $`\psi_1(x) \sim x^2/3`$, $`\psi_1'(x) \sim 2x/3`$, $`\xi_1^{(1)}(y) \sim -i/y`$, and $`\xi_1^{(1)'}(y) \sim +i/y^2`$, we have $`t_{N,1}^{(0)} \to \frac{3\bar{n}^3}{2\bar{\varepsilon} + 1}`$ and $`I(\bar{y}_2) \sim \frac{2}{5\bar{y}_2^3}`$ (Pass 1.3b), so

$$
C_{\text{bulk}}(\omega) \sim \frac{i}{\bar{n}^3}\cdot\frac{9\bar{n}^6}{(2\bar{\varepsilon}+1)^2}\cdot\frac{2}{5\bar{n}^3 x_2^3} = \frac{18 i}{5(2\bar{\varepsilon}+1)^2 x_2^3},
$$

and $`-\frac{16}{9} x_1^6 \left(\frac{18}{5 x_2^3}\right)^2 = -\frac{576}{25}(R_1/R_2)^6`$, yielding $`\mathcal{J}^{\text{QS}}(\omega)`$.

**Step 4 (Uniform sign and rigorous frequency integration):**
Direct algebra (Pass 1.4) yields the exact equal-damping identity

$$
\operatorname{Im}\!\left(\delta_c(\omega)^* \delta_s(\omega)\right) = \frac{\delta^2}{4}\,\frac{\omega_{pA}^2\omega_{pB}^2\,\gamma\omega\,(\omega_{0A}^2 - \omega_{0B}^2)}{\left[(\omega_{0A}^2 - \omega^2)^2 + \gamma^2\omega^2\right]\left[(\omega_{0B}^2 - \omega^2)^2 + \gamma^2\omega^2\right]} > 0 \qquad \forall\,\omega > 0.
$$

Because $`t_{N,1}^{(0)}(\omega)`$ has no zeros on $`(0,\infty)`$ and $`I(\bar{y}_2)`$ is a non-identically-zero analytic function of $`\omega > 0`$ (in fact $`I(\bar{y}_2) \sim \frac{2}{5\bar{y}_2^3}`$ as $`\omega \to 0`$), the leading coefficient

$$
\mathcal{C}_0(T_1, T_2) \equiv -\frac{4\hbar}{9 c^6} \int_0^\infty \frac{d\omega}{2\pi}\left[\nu_{\beta_2}(\omega) - \nu_{\beta_1}(\omega)\right]\omega^6 \left(\operatorname{Im}\frac{\varepsilon_1(\omega)-1}{\varepsilon_1(\omega)+2}\right)^2 |C_{\text{bulk}}(\omega)|^2 \operatorname{Im}\!\left(\chi_A(\omega)^*\chi_B(\omega)\right)
$$

is finite and **strictly nonzero**, with $`\operatorname{sgn}\mathcal{C}_0(T_1, T_2) = -\operatorname{sgn}(T_2 - T_1)`$:
- As $\omega \to 0$, $`\nu_{\beta_2} - \nu_{\beta_1} = O(\omega^{-1})`$, $`\omega^6 |C_{\text{bulk}}|^2 = O(1)`$, $`(\operatorname{Im}\alpha_1)^2 = O(\omega^2)`$, and $`\operatorname{Im}(\chi_A^*\chi_B) = O(\omega)`$, so the integrand is $`O(\omega^2) \to 0`$.
- As $\omega \to \infty$, the Bose factor decays exponentially as $`e^{-\hbar\omega \beta_{\min}}`$ ($`\beta_{\min} = \min(\beta_1, \beta_2)`$).

To exchange the small-$`(R_1, \delta)`$ limit with $`\int_0^\infty d\omega`$ rigorously, set $`\delta = R_1^{1/2}`$ and split the frequency integral at $`\Omega_c = (c/\sqrt{R_1 R_2})`$:
- On $`[0, \Omega_c]`$, $`\omega R_1/c \le \sqrt{R_1/R_2} \to 0`$ uniformly and $`\delta = R_1^{1/2} \to 0`$, so the asymptotic expansion holds uniformly and the integral over $`[0, \Omega_c]`$ divided by $`\delta^2 R_1^6 = R_1^7`$ converges to $`\mathcal{C}_0(T_1, T_2) \neq 0`$.
- On $`[\Omega_c, \infty)`$, the torque–heat bound (`arXiv:2608.24967` Sec. II D) combined with the blackbody bound on $`\mathcal{H}(\omega)`$ bounds $`|\mathcal{J}(\omega)|`$ polynomially in $\omega$, while $`|\nu_{\beta_2}(\omega) - \nu_{\beta_1}(\omega)| \le C e^{-\hbar\omega\beta_{\min}}`$; hence the high-frequency tail is $`O(e^{-\frac{1}{2}\hbar\Omega_c\beta_{\min}}) = O(e^{-c_0 R_1^{-1/2}}) = o(R_1^7)`$.

Therefore $`\tau_z^{(1)}(T_1, T_2) = \mathcal{C}_0(T_1, T_2)\,\delta^2 R_1^6 + o(\delta^2 R_1^6) \neq 0`$ for all sufficiently small $`R_1, \delta > 0`$ and **every** $`T_1 \neq T_2`$. $\square$

---

## 3. Theorem 2: All-Orders Exact 3D Bulk Solution, Direct Stress-Tensor Verification, and Full Frequency Integration

### 3.1 Exact Coupled 3D VSW Radial Maxwell Riccati Equation

To solve the finite-thickness 3D bulk chiral enclosure ($`R_2 \le r \le R_3`$ filled with $`\varepsilon_2(\theta,\phi;\omega) = \bar{\varepsilon} + \delta_c \sin^2\theta\cos(2\phi) + \delta_s\sin^2\theta\sin(2\phi)`$, backed by homogeneous optically thick $`\bar{\varepsilon}(\omega)`$ for $`r > R_3`$) **to all multiple-scattering orders without any perturbation or thin-sheet approximation**, we define the tangential state vectors $`\mathbf{e}(r) = r\mathbf{E}_\parallel(r)`$ and $`\mathbf{k}(r) = r(\hat{\mathbf{r}}\times Z_0\mathbf{H}_\parallel(r))`$ expanded in the orthonormal VSH basis $`\{\mathbf{V}_i\} = \{\mathbf{X}_{lm}, \mathbf{Z}_{lm}\}`$. Eliminating the radial field components $`E_r, H_r`$ algebraically from Maxwell's exact 3D curl equations yields the first-order coupled radial ODE system

$$
\frac{d\mathbf{e}}{dr} = \left[-i k_0 I + \frac{i}{k_0 r^2} B_N\right]\mathbf{k} \equiv A_{ek}(r)\,\mathbf{k}, \qquad
\frac{d\mathbf{k}}{dr} = \left[-i k_0 \mathcal{E}_{\text{vec}} + \frac{i}{k_0 r^2} B_M\right]\mathbf{e} \equiv A_{ke}(r)\,\mathbf{e},
$$

where $`(\mathcal{E}_{\text{vec}})_{ij} = \int_{S^2} \varepsilon_2(\theta,\phi)\,\mathbf{V}_i^*\cdot\mathbf{V}_j\,d\Omega`$, $`B_M = \operatorname{diag}(l(l+1)\,\delta_{P,M})`$, and $`B_N`$ acts on the $`N`$-subspace as $`L_{\text{scal}}\,\mathcal{E}_{\text{scal}}^{-1}\,L_{\text{scal}}`$ with $`(\mathcal{E}_{\text{scal}})_{(l,m),(l',m')} = \int_{S^2}\varepsilon_2 Y_{lm}^* Y_{l'm'}\,d\Omega`$ and $`L_{\text{scal}} = \operatorname{diag}(\sqrt{l(l+1)})`$. Defining the exact surface admittance matrix $`\mathbf{k}(r) = \mathbf{Y}(r)\mathbf{e}(r)`$ transforms this into the numerically stable matrix Riccati ODE

$$
\frac{d\mathbf{Y}}{dr} = A_{ke}(r) - \mathbf{Y}(r)\,A_{ek}(r)\,\mathbf{Y}(r),
$$

integrated backwards from the exact homogeneous radiation condition $`\mathbf{Y}(R_3) = \operatorname{diag}(Y_{\text{out},i}(R_3))`$ (with $`Y_{\text{out},M,l} = i\bar{n}\xi_l^{(1)'}(\bar{y}_3)/\xi_l^{(1)}(\bar{y}_3)`$ and $`Y_{\text{out},N,l} = -i\bar{n}\xi_l^{(1)}(\bar{y}_3)/\xi_l^{(1)'}(\bar{y}_3)`$) to $`r = R_2`$, where matching to vacuum VSWs gives $`S_2`$ (and, in cancellation-free scaled $`(j_l, h_l^{(1)})`$ basis, $`T_2`$).

### 3.2 Independent Direct 3D Maxwell Stress-Tensor and Poynting Surface Integration

In Part 3 of [verify_all.py](verify_all.py), for the finite-thickness 3D bulk shell ($`k_0 = 1.5`$, $`R_1 = 0.6`$, $`R_2 = 1.4`$, $`R_3 = 2.0`$, $`\varepsilon_1 = 2.5 + 1.5i`$, $`\chi_A = 2.5 + 0.5i`$, $`\chi_B = -0.5 + 2.5i`$, $\delta = 0.8$, $`L_{\max} = 4`$), we eigendecompose the incoming thermal field covariance $`C_{\text{in}} = W(I - S_2 S_2^\dagger)W^\dagger`$, reconstruct the complete 3D vector fields $`(\mathbf{E}(r,\theta,\phi), \mathbf{H}(r,\theta,\phi))`$ of every thermal eigenmode, and numerically integrate the radial Poynting vector and the $r\phi$ Maxwell stress tensor directly over **two distinct spheres** $r = 0.85$ and $r = 1.15$ inside the vacuum gap:

| Quantity (3D Finite-Thickness Bulk Shell, $`L_{\max} = 4`$) | Trace Formula | Direct Surface Integral ($`r = 0.85`$) | Direct Surface Integral ($`r = 1.15`$) | Max Abs. Diff |
| :--- | :---: | :---: | :---: | :---: |
| Spectral heat factor $`\mathcal{H}(\omega)`$ | `1.95843345763162` | `1.95843345763162` | `1.95843345763161` | `6.66e-15` |
| Spectral torque factor $`\mathcal{J}(\omega)`$ | `-1.52253565116406e-03` | `-1.52253565122918e-03` | `-1.52253565120265e-03` | `6.51e-14` |

Reciprocity error is $`\|S_2^T - P S_2 P\|_\infty = 3.04 \times 10^{-16}`$ and strict passivity holds with $`\lambda_{\min}(I - S_2^\dagger S_2) = 1.721 \times 10^{-2} > 0`$. This confirms independently to 13–14 significant digits that the trace formula equals the exact 3D Maxwell stress-tensor torque and is strictly radius-independent across the vacuum gap.

### 3.3 Verification of Theorem 1 and Full Frequency-Integrated Physical Torque ($`T_1 = 300\text{ K}, T_2 = 600\text{ K}`$)

1. **All-orders bulk ODE vs. Theorem 1 (Part 4.1–4.2):** Integrating the Riccati ODE to $`R_3 = 10`$ (deeply optically thick, $\gg$ skin depth) reproduces the exact closed-form semi-infinite bulk formula of Theorem 1 as $`R_1, \delta \to 0`$ with ratio `1.01774095` at $`R_1 = \text{mod} = 0.10`$, `1.00470863` at $0.05$, and `1.00075703` at $0.02$ (reciprocity residual $`\le 4.48 \times 10^{-16}`$). The retarded formula reproduces the exact quasistatic constant $-\frac{576}{25}$ with ratio `1.0000003609` at $`k_0 = 10^{-4}`$.
2. **Macroscopic causal Drude–Lorentz realization and full frequency integration (Part 4.3–4.4):** Set length scale $`L_0 = 5\,\mu\text{m}`$ ($`\omega_{\text{unit}} = c/L_0 \approx 5.9958 \times 10^{13}\text{ rad/s}`$), $`R_1 = 0.6 L_0 = 3\,\mu\text{m}`$, $`R_2 = 1.4 L_0 = 7\,\mu\text{m}`$, $`R_3 = 2.0 L_0 = 10\,\mu\text{m}`$, $\delta = 0.8$, and dimensionless causal Lorentz parameters (in units of $`u = \omega/\omega_{\text{unit}}`$):

   ```math
   \varepsilon_1(u) = 1 + \frac{2.0^2}{1.5^2 - u^2 - 0.6iu}, \qquad
   \chi_A(u) = \frac{2.2^2}{2.0^2 - u^2 - 0.6iu}, \qquad
   \chi_B(u) = \frac{2.2^2}{1.0^2 - u^2 - 0.6iu}.
   ```

   At the thermal-resonance peak $u = 2.0$, multipole and step-size convergence is clean:
   - $`L_{\max} = 3`$: $`\mathcal{J}(2.0) = -8.740318 \times 10^{-3}`$ ($`N_{\text{steps}} = 40`$ and $80$ agree to 7 digits),
   - $`L_{\max} = 4`$: $`\mathcal{J}(2.0) = -9.020823 \times 10^{-3}`$ ($`N_{\text{steps}} = 40`$ and $80$ agree to 7 digits),
   - $`L_{\max} = 5`$: $`\mathcal{J}(2.0) = -9.086950 \times 10^{-3}`$ ($`\text{rec} = 6.75 \times 10^{-16}`$, $`\text{pass} = 0.118 > 0`$).

   Integrating over the full thermal spectrum at $`T_1 = 300\text{ K}`$ and $`T_2 = 600\text{ K}`$ using the cancellation-free scaled $`(T_1, T_2)`$ formulation shows that **$`\mathcal{J}(u) < 0`$ at every single quadrature node** across $`u \in [0.02, 12]`$ with maximum reciprocity error $9.49 \times 10^{-16}$:
   - $`L_{\max} = 3`$ (56 nodes, $`u \le 10`$): $\int \Delta\nu\,\mathcal{J}\,du = -2.06389271 \times 10^{-3}$,
   - $`L_{\max} = 4`$ (56 nodes, $`u \le 10`$): $\int \Delta\nu\,\mathcal{J}\,du = -2.09280610 \times 10^{-3}$,
   - $`L_{\max} = 4`$ (78 nodes, $`u \le 12`$): $\int \Delta\nu\,\mathcal{J}\,du = -2.09281028 \times 10^{-3}$ (quadrature convergence $`2.0 \times 10^{-6}`$).

   Converting to SI units gives:

   ```math
   H^{(1)}(300\text{ K}, 600\text{ K}) = 2.284057 \times 10^{-7}\text{ W}, \qquad
   \tau_z^{(1)}(300\text{ K}, 600\text{ K}) = -2.106090 \times 10^{-24}\text{ N}\cdot\text{m}.
   ```

   For a dielectric sphere of mass density $\rho = 2500\text{ kg/m}^3$ and radius $`R_1 = 3\,\mu\text{m}`$ ($`I_z = \frac{8\pi}{15}\rho R_1^5 \approx 1.018 \times 10^{-24}\text{ kg}\cdot\text{m}^2`$), this steady reciprocal radiative torque produces a macroscopic angular acceleration $`|\tau_z^{(1)}|/I_z \approx 2.07\text{ rad/s}^2`$.

---

## 4. Theorem 3: 50-Digit Certification for the 3D Sheet-Coated Spherical Enclosure

In the thin-coating limit $`h = R_3 - R_2 \to 0`$ with $`Y_s(\theta,\phi;\omega) = -i\omega\varepsilon_0 h[\varepsilon_{\text{coat}}(\theta,\phi;\omega) - 1] = Y_0(\omega) + Y_c(\omega)\sin^2\theta\cos(2\phi) + Y_s'(\omega)\sin^2\theta\sin(2\phi)`$ (in units of $`1/Z_0`$, with $`\operatorname{Re} Y_s(\theta,\phi) > 0`$ everywhere on $`S^2`$) lining a uniform optically thick spherical shell $`r > R_2`$ ($`\varepsilon_2`$), the boundary condition $`\hat{\mathbf{r}}\times(\mathbf{H}^+ - \mathbf{H}^-) = Y_s \mathbf{E}_\parallel`$ at $`r = R_2`$ reduces to an exact finite-bandwidth linear system in VSHs. Repeating the dipole perturbation derivation of Section 2.3 yields the elementary closed-form formula

$$
\mathcal{J}_{\text{sheet}}(\omega) = -\frac{64}{225} (k_0 R_1)^6 \left(\operatorname{Im}\frac{\varepsilon_1(\omega)-1}{\varepsilon_1(\omega)+2}\right)^2 \left|C_{N,1}(\omega)\right|^2 \operatorname{Im}\!\left(Y_c(\omega)^* Y_s'(\omega)\right) + O\!\left(x_1^6 \delta^3, x_1^8 \delta^2\right),
$$

where $`C_{N,1}(\omega) = -\left[(Y_{\text{out},N,1} - Y_0)\psi_1'(x_2) + i\psi_1(x_2)\right]^{-2}`$.

In Part 2 of [verify_all.py](verify_all.py), all VSH angular matrix elements for $`L_{\max} = 3`$ ($`N = 30`$ vector modes) are computed **symbolically in exact rational arithmetic** via `SymPy` (zero quadrature error) and evaluated at **50 decimal digits** in `mpmath` ($`k_0 = 1.5, R_1 = 0.6, \varepsilon_1 = 2.5 + 1.5i, R_2 = 1.4, \varepsilon_2 = 2.0 + 1.0i, Y_0 = 1, Y_c = 0.8, Y_s' = 0.8i`$):

- Body 1 & Body 2 Lorentz reciprocity: $`\|S_1^T - P S_1 P\|_\infty = 0.0`$, $`\|S_2^T - P S_2 P\|_\infty = 5.90603 \times 10^{-52}`$.
- Strict passivity: $`\lambda_{\min}(I - S_1^\dagger S_1) = 2.324632 \times 10^{-5} > 0`$, $`\lambda_{\min}(I - S_2^\dagger S_2) = 1.925857 \times 10^{-1} > 0`$.
- Equilibrium cancellation (Proposition 1): $`|\mathcal{J}_2^{(1)} + \mathcal{J}_1^{(1)}| = 9.18763 \times 10^{-52}`$.
- Certified nonzero spectral fluxes:

  ```math
  \mathcal{H}(\omega) = 2.0411012657541731221493470214583669, \qquad
  \mathcal{J}(\omega) = -0.0015174074706396474781966726915096136.
  ```

- Symmetry controls: mirror-symmetric control ($`Y_c = Y_s' = 0.4`$) yields $`|\mathcal{J}| = 1.04405 \times 10^{-53}`$; chirality reversal ($`Y_s' \to -Y_s'`$) yields $`|\mathcal{J}(+) + \mathcal{J}(-)| = 1.33116 \times 10^{-51}`$.
- Asymptotic certification at $`R_1 = 10^{-4}, \delta = 10^{-4}`$: $`\mathcal{J}_{\text{exact}} / \mathcal{J}_{\text{sheet}} = 1.0000000199152`$ (error $`1.99 \times 10^{-8} = O(R_1^2, \delta^2)`$).

---

## 5. Corollary 1: Purely Geometric Chirality with a Single Homogeneous Bulk Material

Material inhomogeneity in Body 2 is **not** necessary: a **single homogeneous, isotropic, passive, Lorentz-reciprocal bulk dielectric** suffices when the cavity wall geometry breaks axial and mirror symmetries. Consider a $`z`$-invariant ($`k_z = 0`$, TM polarization $`\mathbf{E} = E_z\hat{\mathbf{z}}`$) homogeneous isotropic cylinder of radius $`R_1 = 0.6`$ ($`\varepsilon_1 = 2.5 + 1.5i`$) inside a homogeneous isotropic optically thick bulk enclosure ($`\varepsilon_2 = 4.0 + 1.5i`$) filling $`r \ge R_2(\phi)`$ with the smooth $`C_2`$-symmetric chiral boundary

$$
R_2(\phi) = R_2\left[1 + d_1\cos(2\phi) + d_2\cos(4\phi - \alpha)\right], \qquad R_2 = 1.5,\quad d_1 = d_2 = 0.10,\quad k_0 = 2.5.
$$

By $`C_2`$ symmetry, the net linear force vanishes identically. Because the direct $\Delta m = \pm 4$ harmonic ($`d_2`$) interferes with the two-step $\Delta m = \pm 2 \pm 2$ path ($`d_1^2`$) through the complex dispersive/lossy cavity propagator, mirror symmetry is broken at cubic order $`O(d_1^2 d_2 \sin\alpha)`$.

Solving the exact Helmholtz transmission problem via the well-conditioned **Müller–Kress second-kind boundary integral equation** (which cancels all $1/R^2$ hypersingularities and $\ln R$ single-layer singularities analytically and integrates residual logarithmic terms via exact Kress trigonometric quadrature; Part 5 of [verify_all.py](verify_all.py)) yields:

| Configuration ($`M = 10`$) | $`N_{\text{pts}}`$ | $`\operatorname{cond}(\text{BIE})`$ | Reciprocity $`\Vert S_2^T - P S_2 P\Vert _\infty`$ | $`\mathcal{H}(\omega)`$ | $`\mathcal{J}(\omega)`$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Chiral ($`\alpha = +\pi/2`$) | 64 | 10.8 | `1.77e-08` | `2.885527853732` | `-1.171885741128e-02` |
| Chiral ($`\alpha = +\pi/2`$) | 96 | 10.8 | `6.38e-14` | `2.885527853738` | `-1.171885741319e-02` |
| Mirror control ($`\alpha = 0`$) | 96 | 10.5 | `2.29e-14` | `2.875593052964` | `+5.54e-13` |
| Reversed chirality ($`\alpha = -\pi/2`$) | 96 | 10.8 | `6.45e-14` | `2.885527853736` | `+1.171885741802e-02` |

Thus even a single homogeneous passive dielectric with purely geometric wall chirality produces a large steady torque ($`|\mathcal{J}/\mathcal{H}| = 4.06 \times 10^{-3}`$).

---

## 6. Verified Sources Used

All references below were downloaded and directly inspected from their source `.tex` files:

1. D. Shah, K. Asheichyk, D. Gelbwaser-Klimovsky, N. Graham, M. Kardar, and M. Krüger, *"Heat Transfer and Torque in Enclosing Cylindrical Configurations with Nonreciprocal Materials,"* [arXiv:2608.24967](https://arxiv.org/abs/2608.24967) (2026) — Abstract; Sec. II A–E, Eqs. (5)–(17) (trace expressions for enclosed heat transfer and torque, torque–heat bound, and proof of reciprocity cancellation when both bodies are rotationally symmetric).
2. M. T. H. Reid, O. D. Miller, A. G. Polimeridis, A. W. Rodriguez, E. M. Tomlinson, and S. G. Johnson, *"Photon Torpedoes and Rytov Pinwheels: Integral-Equation Modeling of Non-Equilibrium Fluctuation-Induced Forces and Torques on Nanoparticles,"* [arXiv:1708.01985](https://arxiv.org/abs/1708.01985) (2017) — Sec. III.4 (volume-current torque trace formulas); Sec. V.2–V.3, Figs. 6–8 (self-rotation of Rytov pinwheels and torque on a non-axisymmetric cold gold microgear).
3. M. Krüger, G. Bimonte, T. Emig, and M. Kardar, *"Trace formulae for non-equilibrium Casimir interactions, heat radiation and heat transfer for arbitrary objects,"* Phys. Rev. B **86**, 115423 (2012), DOI: `10.1103/PhysRevB.86.115423`, [arXiv:1207.0374](https://arxiv.org/abs/1207.0374) — Sec. III, Sec. V, and Sec. VII (basis-independent trace formalism, field correlators, symmetry and positivity of radiative heat transfer, and partial-wave scattering representation).
