# Proton and Neutron Response Factors of Atomic Clock Transitions to Isotropic SME Matter-Gravity Coefficients

## 1. Executive Summary and Resolution of the Open Problem

In the minimal gravitationally coupled Standard-Model Extension (SME) [Kostelecký & Tasson, *Phys. Rev. D* **83**, 016013 (2011), `arXiv:1006.4106`], each matter species $w \in \{e, p, n\}$ carries a dimensionless isotropic Lorentz-violating coefficient $\bar{c}^w_{TT} \equiv (\bar{c}^w)_{00}$ (in the Sun-centered celestial equatorial frame). In a static Newtonian gravitational potential $U(\mathbf{r}) = +GM/r > 0$, an atomic clock transition of local proper frequency $\nu_{\mathrm{local}}(U)$ exhibits an anomalous gravitational redshift

$$\left(\frac{\delta\nu}{\nu}\right)_{\mathrm{gr}} = \left(1 + \xi_{\mathrm{clock}}\right)\frac{\Delta U}{c^2}, \qquad \xi_{\mathrm{clock}} \equiv -\frac{\partial \ln \nu_{\mathrm{local}}}{\partial (U/c^2)} = \sum_{w=e,p,n} \xi_w\,\bar{c}^w_{TT} = -\frac{2}{3}\sum_{w=e,p,n} R_w\,\bar{c}^w_{TT}. \tag{1}$$

For the electron sector, *ab initio* relativistic Dirac–Hartree–Fock and configuration-interaction calculations provide the transition-specific sensitivity factors $R_e$ [Dzuba & Flambaum, *Phys. Rev. D* **95**, 015019 (2017), `arXiv:1608.06050`], e.g., $R_e = -1.9$ for $^{171}\mathrm{Yb}^+$ E3 ($\xi_e = +1.267$) and $R_e = +1.48$ for $^{171}\mathrm{Yb}^+$ E2 ($\xi_e = -0.987$, $\Delta R_e = 3.38$). For protons and neutrons, however, existing optical-clock redshift analyses—including Qin et al. [*Phys. Rev. D* **111**, 055008 (2025), `arXiv:2503.13564`, Eqs. (7)–(9)] and the 2026 NPL–PTB $^{171}\mathrm{Yb}^+$ E3 international fiber comparison [Tofful et al., `arXiv:2610.29980`]—extrapolated a nonrelativistic **hydrogen hyperfine** scaling formula $\nu_{\mathrm{H,HFS}} \propto (m_e m_p)^2/(m_e+m_p)^3$ to arbitrary optical clocks $O$ by substituting $m_p \to M_O$ and $\bar{c}^p_{00} \to \bar{c}^O_{00} = M_O^{-1}\sum_k N^k m_k \bar{c}^k_{00}$, obtaining

$$\xi_O^{\mathrm{Qin}} = -\frac{4}{3}\bar{c}^e_{TT} + \frac{2}{3}\frac{Z m_p}{M_O}\bar{c}^p_{TT} + \frac{2}{3}\frac{N m_n}{M_O}\bar{c}^n_{TT} + O(m_e/M_O). \tag{2}$$

This extrapolation is physically invalid for purely electronic optical transitions: the $O(1)$ nuclear-mass weight $+\frac{2}{3}\bar{c}^p_{TT}$ in the hydrogen $21\text{-cm}$ hyperfine line originates solely from the inverse proton mass inside the nuclear magneton $\mu_p \propto e\hbar/(2 m_p c)$, which does **not** enter optical electronic transition energies. Indeed, Kostelecký & Tasson [`arXiv:1006.4106`, Eq. (201)] already showed that for the optical Bohr transitions of hydrogen, the proton sensitivity is suppressed by $m_e/m_p$:

$$\xi_{\mathrm{H,Bohr}} = -\frac{2}{3(m_p + m_e)}\left(m_p \bar{c}^e_{TT} + m_e \bar{c}^p_{TT}\right) \approx -\frac{2}{3}\bar{c}^e_{TT} - \frac{2}{3}\frac{m_e}{m_p}\bar{c}^p_{TT}. \tag{3}$$

In this work, we derive from first principles and evaluate with full atomic and nuclear-structure uncertainty budgets the complete transition-level proton and neutron response factors $(\xi_p, \xi_n)$ and equivalent $(R_p, R_n)$ for all five benchmark optical clocks ($^{171}\mathrm{Yb}^+$ E2, $^{171}\mathrm{Yb}^+$ E3, $^{87}\mathrm{Sr}$, $^{27}\mathrm{Al}^+$, $^{199}\mathrm{Hg}^+$) alongside the $^{133}\mathrm{Cs}$ microwave hyperfine control and bulk free-fall weak-equivalence-principle (WEP) parameters $\beta_{\mathrm{Earth}}$ and $\beta_{\mathrm{SiO}_2}$. Our main findings are:

1. **Exact Four-Channel Separation**: The transition-level nucleon response of any optical clock decomposes rigorously into three nuclear-atomic channels—(1) nuclear recoil / mass shift (NMS + SMS), (2) gravitational-potential-induced nuclear charge-radius field shift ($\delta\langle r_c^2\rangle$), and (3) residual hyperfine / nuclear magnetic-moment shifts—strictly separated from (4) the bulk free-fall WEP parameter $\beta_{\mathrm{Earth}}$ (or $\beta_{\mathrm{SiO}_2}$).
2. **Dominance of Nuclear Field Shift in Heavy Clocks and Recoil in Light Clocks**: In heavy optical clocks, the nuclear charge-radius shift induced by rescaling bound nucleon kinetic masses dominates by one to two orders of magnitude over nuclear recoil: $\xi_p = +3.07(43)\times 10^{-4}, \xi_n = +2.70(37)\times 10^{-4}$ for $^{171}\mathrm{Yb}^+$ E3; $\xi_p = -1.19(17)\times 10^{-4}, \xi_n = -8.2(2.0)\times 10^{-5}$ for $^{171}\mathrm{Yb}^+$ E2; and $\xi_p = +3.97(53)\times 10^{-4}, \xi_n = +3.96(58)\times 10^{-4}$ for $^{199}\mathrm{Hg}^+$ (mean-field Skyrme–Hartree–Fock baseline, with short-range correlations enhancing $|S_r^{p,n}|$ by $\sim 1.3\text{--}1.8\times$). In light $^{27}\mathrm{Al}^+$, nuclear recoil (NMS + SMS) dominates ($>96\%$), giving $\xi_p = -1.65(28)\times 10^{-5}, \xi_n = -1.75(31)\times 10^{-5}$. In $^{87}\mathrm{Sr}$, field shift and recoil have the same sign and add constructively ($\xi_p = -1.16(12)\times 10^{-5}, \xi_n = -9.2(1.3)\times 10^{-6}$).
3. **Major Revisions to Published Experimental Bounds**:
   - **Remote identical-clock comparisons** (NPL–PTB $^{171}\mathrm{Yb}^+$ E3 [`arXiv:2610.29980`], RIKEN $^{87}\mathrm{Sr}$ [`arXiv:2503.13564` Table I], European Sr network [Table III]): because $|\xi_{\mathrm{clock}}^{(p,n)}| \lesssim 4\times 10^{-4} \ll |\beta_{\mathrm{Earth}}^{(p,n)}| \approx 0.32\text{--}0.34$, the measured signal $\xi_{\mathrm{clock}} - \beta_{\mathrm{Earth}}$ is **$99.9\%$ pure bulk free-fall $-\beta_{\mathrm{Earth}}$**. Removing the spurious $O(1)$ term in Eq. (2) weakens published $\bar{c}^p_{TT}$ and $\bar{c}^n_{TT}$ bounds by **$1.87\times\text{--}2.19\times$** (e.g., NPL–PTB revises from $-3.9(3.2)\times 10^{-5}$ / $-3.3(2.7)\times 10^{-5}$ to $-7.5(6.2)\times 10^{-5}$ / $-7.1(5.9)\times 10^{-5}$ with HMW $\beta_{\mathrm{Earth}}$) and shows they depend critically on setting $\alpha(\bar{a}^w_{\mathrm{eff}})_T = 0$.
   - **Co-located $^{27}\mathrm{Al}^+/^{199}\mathrm{Hg}^+$ null-redshift test I** (Rosenband et al. 2008; Qin et al. Table II): $\beta_{\mathrm{Earth}}$ and $\bar{a}_{\mathrm{eff}}$ cancel identically, so the test cleanly isolates $\bar{c}^w_{TT}$, but the true differential sensitivity $\Delta\xi_p = -4.14(53)\times 10^{-4}$, $\Delta\xi_n = -4.14(58)\times 10^{-4}$ is **$129\times$ smaller** than Qin et al.'s spurious $\pm 0.053$, relaxing the true bound from $\pm 3.0(5.7)\times 10^{-6}$ to $-3.9(7.3)\times 10^{-4}$.
   - **New Pure-$\bar{c}_{TT}$ Bound from Same-Species $^{171}\mathrm{Yb}^+$ E3/E2** (Filzinger et al. [`arXiv:2301.03433`]): whereas Eq. (2) predicted identically zero nucleon sensitivity for same-species comparisons, the opposite-sign E3 ($F_{\mathrm{FS}} > 0$) and E2 ($F_{\mathrm{FS}} < 0$) field shifts add constructively to give $\Delta\xi_p = +4.31(60)\times 10^{-4}$ and $\Delta\xi_n = +3.57(50)\times 10^{-4}$ (conservative mean-field SHF floor). Combined with the PTB annual modulation limit $\xi_{\mathrm{E3}} - \xi_{\mathrm{E2}} = -1.67(2.09)\times 10^{-8}$, this establishes **new, bulk-free-fall-free constraints** $\bar{c}^p_{TT} = -3.9(4.8)\times 10^{-5}$ ($|\bar{c}^p_{TT}| < 1.6\times 10^{-4}$ at $95\%$ CL including $1\sigma$ theory uncertainty) and $\bar{c}^n_{TT} = -4.7(5.8)\times 10^{-5}$ ($|\bar{c}^n_{TT}| < 1.9\times 10^{-4}$ at $95\%$ CL).

---

## 2. First-Principles SME Matter-Gravity Hamiltonian and Composite-Body Scaling

### 2.1 Local Orthonormal-Frame Dirac and Foldy–Wouthuysen Scaling

In the minimal gravitationally coupled SME [`arXiv:1006.4106`], the single-species fermion action in a weak static gravitational field $g_{00} = 1 - 2U/c^2$, $g_{ij} = -(1 + 2U/c^2)\delta_{ij}$ (signature $(+,-,-,-)$, $U = +GM/r > 0$) contains the spin-independent traceless isotropic background tensor $\bar{c}^w_{\mu\nu} = \mathrm{diag}(\bar{c}^w_{00}, \frac{1}{3}\bar{c}^w_{00}, \frac{1}{3}\bar{c}^w_{00}, \frac{1}{3}\bar{c}^w_{00})$, where $\bar{c}^w_{00} \equiv \bar{c}^w_{TT}$ up to negligible $O(v_\oplus^2/c^2 \sim 10^{-8})$ boost corrections.

Transforming to a local orthonormal tetrad $e^\mu{}_a = \mathrm{diag}(1 + U/c^2, (1 - U/c^2)\delta^j_k)$ yields the local-frame components (verified symbolically in `verify_all.py`, Module 1):

$$\hat{c}^w_{00} = \left(1 + 2\frac{U}{c^2}\right)\bar{c}^w_{TT}, \qquad \hat{c}^w_{jk} = \left(1 - 2\frac{U}{c^2}\right)\frac{\bar{c}^w_{TT}}{3}\delta_{jk}. \tag{4}$$

For a minimally coupled Dirac fermion with $D_a = \partial_a + i q A_a$, the local-frame Dirac equation $[i(\gamma^a + \hat{c}^{w,ba}\gamma_b)D_a - m_w]\psi_w = 0$ has $\Gamma^0 = (1 + \hat{c}^w_{00})\gamma^0$ and $\Gamma^j = (1 - \hat{c}^w_{jj})\gamma^j$. Dividing through by $(1 + \hat{c}^w_{00})$ to normalize the canonical time derivative $i\psi_w^\dagger \partial_\tau \psi_w$ gives the local Dirac Hamiltonian:

$$H_D^w = c\,\vec{\alpha}\cdot\vec{\pi}\left(1 - \frac{4}{3}\bar{c}^w_{TT} - \frac{4}{3}\bar{c}^w_{TT}\frac{U}{c^2}\right) + \beta m_w c^2\left(1 - \bar{c}^w_{TT} - 2\bar{c}^w_{TT}\frac{U}{c^2}\right) + q A_0, \tag{5}$$

where $\vec{\pi} = \vec{p} - q\vec{A}$. Performing an exact Foldy–Wouthuysen transformation using $(\vec{\alpha}\cdot\vec{\pi})^2 = \vec{\pi}^2 - q\hbar\vec{\sigma}\cdot\vec{B}$ yields the nonrelativistic local-frame Hamiltonian to linear order in $\bar{c}^w_{TT}$ and $U/c^2$:

$$H_{\mathrm{FW}}^w = m_{\mathrm{eff},w} c^2 + q A_0 + \frac{1}{2 m_w}\left(1 - \frac{5}{3}\bar{c}^w_{TT} - \frac{2}{3}\bar{c}^w_{TT}\frac{U}{c^2}\right)\left[(\vec{p} - q\vec{A})^2 - q\hbar\vec{\sigma}\cdot\vec{B}\right]. \tag{6}$$

Absorbing the unobservable $U=0$ constant factor $(1 - \frac{5}{3}\bar{c}^w_{TT})^{-1}$ into the physical free-particle inertial mass $m_w^{\mathrm{phys}} \equiv m_w(1 + \frac{5}{3}\bar{c}^w_{TT})$ (matching Hohensee, Müller & Wiringa [`arXiv:1308.2936`, Eq. (1)] identically), we obtain two fundamental local-frame scaling laws:

1. **Kinetic mass and Dirac + orbital magnetic moment**:
   $$\frac{m_{\mathrm{kin},w}(U)}{m_w^{\mathrm{phys}}} = 1 + \frac{2}{3}\bar{c}^w_{TT}\frac{U}{c^2}, \qquad \frac{\mu_{w,\mathrm{orb+Dirac}}(U)}{\mu_{w,\mathrm{orb+Dirac}}(0)} = \frac{m_w^{\mathrm{phys}}}{m_{\mathrm{kin},w}(U)} = 1 - \frac{2}{3}\bar{c}^w_{TT}\frac{U}{c^2}. \tag{7}$$
   Equivalently, the local kinetic-energy perturbation is
   $$\delta H_{\mathrm{kin},\mathrm{local}}^w(U) = -\frac{2}{3}\bar{c}^w_{TT}\frac{U}{c^2}\,T_w, \qquad T_w = \sum_{j=1}^{N^w} \frac{\mathbf{p}_{w,j}^2}{2 m_w^{\mathrm{phys}}}. \tag{8}$$
2. **Anomalous (Pauli) magnetic moment**: If an anomalous magnetic moment is modeled at the nucleon effective-field-theory level by a Lorentz-invariant dimension-5 Pauli operator $\mathcal{L}_{\mathrm{Pauli}} = \frac{\kappa_w e}{4 m_w}\bar{\psi}_w\sigma^{ab}F_{ab}\psi_w$ without an accompanying explicit $\bar{c}^w$-Pauli counterterm, dividing the Dirac equation by $(1 + \hat{c}^w_{00})$ rescales $\mu_{w,\mathrm{Pauli}}$ by $(1+\hat{c}^w_{00})^{-1}$, yielding
   $$\frac{\mu_{w,\mathrm{Pauli}}(U)}{\mu_{w,\mathrm{Pauli}}(0)} = \frac{1 + \bar{c}^w_{TT}}{1 + (1 + 2U/c^2)\bar{c}^w_{TT}} = 1 - 2\bar{c}^w_{TT}\frac{U}{c^2}, \tag{9}$$
   which differs by a factor of $3$ from the minimal Dirac/orbital scaling in Eq. (7). This distinction is immaterial for optical clocks (Section 5) but produces an $O(1)$ hadronic model dependence in microwave hyperfine clocks such as $^{133}\mathrm{Cs}$.

### 2.2 Exact Redshift Sign Convention and Consistency Across Literature

In coordinate time $t$, proper time runs as $d\tau = (1 - U/c^2)dt$, so a clock with local proper transition frequency $\nu_{\mathrm{local}}(U) = \nu_0\left(1 + \frac{\partial\ln\nu_{\mathrm{local}}}{\partial(U/c^2)}\frac{U}{c^2}\right)$ ticks at coordinate rate

$$\nu_{\mathrm{coord}}(U) = \left(1 - \frac{U}{c^2}\right)\nu_{\mathrm{local}}(U) = \nu_0\left[1 - \left(1 - \frac{\partial\ln\nu_{\mathrm{local}}}{\partial(U/c^2)}\right)\frac{U}{c^2}\right] = \nu_0\left[1 - (1 + \xi_{\mathrm{clock}})\frac{U}{c^2}\right]. \tag{10}$$

Comparing with Eq. (1) fixes the exact sign identity

$$\xi_{\mathrm{clock}} = -\frac{\partial\ln\nu_{\mathrm{local}}}{\partial(U/c^2)} = -\frac{2}{3}\sum_{w=e,p,n} R_w\,\bar{c}^w_{TT}. \tag{11}$$

Every literature convention matches Eq. (11) identically (verified in `verify_all.py`, Module 1):
- **Electronic sector**: From Eq. (8) and the Hellmann–Feynman theorem for a transition $b \to a$ ($\hbar\omega = E_a - E_b > 0$), $\frac{\delta\nu_{\mathrm{local}}}{\nu} = -\frac{2}{3}\bar{c}^e_{TT}\frac{U}{c^2}\frac{\langle T_e\rangle_a - \langle T_e\rangle_b}{E_a - E_b} = +\frac{2}{3} R_e \bar{c}^e_{TT}\frac{U}{c^2}$, where $R_e \equiv -\frac{\Delta E_a^{\mathrm{kin}} - \Delta E_b^{\mathrm{kin}}}{E_a - E_b}$ ($R_e = +1$ in the nonrelativistic virial limit) [Dzuba & Flambaum `arXiv:1608.06050`, Eq. (5), noting that Ref. `1608.06050` defines $U_{\mathrm{DF}} = -GM/r = -U < 0$ so $\delta H = +\frac{2}{3}c_{00}\frac{U_{\mathrm{DF}}}{c^2}T$ is identical to Eq. (8)]. Hence $\xi_{\mathrm{clock}}^{(e)} = -\frac{2}{3}R_e \bar{c}^e_{TT}$: for Bohr hydrogen ($R_e = +1$), $\xi_{\mathrm{H,Bohr}}^{(e)} = -\frac{2}{3}\bar{c}^e_{TT}$ [matching `arXiv:1006.4106` Eq. (201)]; for $^{171}\mathrm{Yb}^+$ E3 ($R_e = -1.9$), $\xi_{\mathrm{E3}}^{(e)} = +1.267\,\bar{c}^e_{TT}$, reproducing NPL–PTB's $\bar{c}^e_{TT} = -2.4(2.0)\times 10^{-5}/1.267 = -1.9(1.5)\times 10^{-5}$ [`arXiv:2610.29980`, Eq. (4)].
- **Co-located frequency ratios**: When two co-located clocks $A, B$ experience a solar potential variation $\delta U = +\delta(GM_\odot/r) = -\delta\Phi$, their fractional ratio shifts by $\frac{\delta(\nu_A/\nu_B)}{\nu_A/\nu_B} = -(\xi_A - \xi_B)\frac{\delta U}{c^2} = +(\xi_A - \xi_B)\frac{\delta\Phi}{c^2}$. For $^{171}\mathrm{Yb}^+$ E3/E2 [`arXiv:2301.03433`], $\kappa_\alpha = -2.4(3.0)\times 10^{-9}$ with $K_\alpha(\mathrm{E3}-\mathrm{E2}) = -6.95$ gives $\xi_{\mathrm{E3}} - \xi_{\mathrm{E2}} = -K_\alpha\kappa_\alpha = -1.67(2.09)\times 10^{-8}$ and $\bar{c}^e_{TT} = -1.67(2.09)\times 10^{-8} / (+2.253) = -7.4(9.3)\times 10^{-9}$, matching Table II of Dzuba, Flambaum & Mansour [`arXiv:2402.09643`] in both sign and magnitude.

### 2.3 Composite-Nucleus Gravitational and Inertial Mass: Nonrelativistic HMW vs Covariant EMT

To evaluate nuclear recoil (Channel 1) and bulk free fall (Channel 4) consistently, we require both the gravitational mass $M_{N,\mathrm{grav}}$ and the potential-dependent center-of-mass inertial mass $M_{N,\mathrm{kin}}(U)$ of a bound nucleus $N(Z, N_n)$ of physical rest mass $M_N$, containing constituent bound kinetic energies $T_p, T_n$.

In the local orthonormal frame, let the composite nucleus move with center-of-mass velocity $V$ along $\hat{x}$ ($\gamma = (1 - V^2/c^2)^{-1/2}$). For constituent species $w$ with rest-frame energy-momentum tensor $\langle\Theta_w^{00}\rangle_{\mathrm{rest}} = N^w m_w^{\mathrm{bare}} c^2 + T_w$ and isotropic kinetic pressure $\langle\Theta_w^{ij}\rangle_{\mathrm{rest}} = \frac{2}{3}T_w \delta^{ij}$ (while the total nuclear virial theorem enforces $\sum_w \langle\Theta_w^{ij}\rangle_{\mathrm{rest}} + \langle\Theta_{\mathrm{int}}^{ij}\rangle_{\mathrm{rest}} = 0$, the matter-sector $\bar{c}^w_{\mu\nu}$ couples only to the constituent matter stress $\Theta_w^{\alpha\beta}$ under the standard minimal-SME assumption $\bar{c}^{\mathrm{int}}_{\mu\nu} = 0$), the covariant SME perturbation to the composite Lagrangian is

$$\delta L_w = \frac{1}{\gamma}\hat{c}^w_{\mu\nu}\Lambda^\mu{}_\alpha(V)\Lambda^\nu{}_\beta(V)\langle\Theta_w^{\alpha\beta}\rangle_{\mathrm{rest}}. \tag{12}$$

In `verify_all.py` (Module 1), we cross-checked Eq. (12) against an independent microscopic calculation of an isotropic 3D relativistic particle ensemble bouncing inside a box moving at velocity $V$, properly weighted by the relativistic center-of-mass period factor $dt_{\mathrm{local}}/dt_{\mathrm{CM}} = \gamma(1 + V u_x/c^2)$: the two derivations agree **identically** (`dL_box - dL_cov_EMT = 0`) across all eight $O(\bar{c}^w_{TT}, V^2, u^2, U)$ terms!

Rewriting the bare mass in terms of physical free-nucleon masses $m_w^{\mathrm{phys}} = m_w^{\mathrm{bare}}(1 + \frac{5}{3}\bar{c}^w_{TT})$ and physical bound kinetic energy $T_w = \langle p^2\rangle/(2 m_w^{\mathrm{phys}})$ (so $M_N^{\mathrm{bare}} = M_N + \sum_w \frac{5}{3}\bar{c}^w_{TT}(T_w/c^2 - N^w m_w^{\mathrm{phys}})$) yields the exact composite-nucleus rest energy, gravitational mass, and local inertial mass (setting $\bar{a}_{\mathrm{eff}} = 0$):

$$E_{N,\mathrm{rest}}(U) = M_N c^2 - \frac{8}{3}\sum_w N^w m_w c^2\bar{c}^w_{TT} - \sum_w\left(2 N^w m_w c^2 + \frac{2}{3} T_w\right)\bar{c}^w_{TT}\frac{U}{c^2}, \tag{13}$$

$$M_{N,\mathrm{grav}} = M_N + \sum_w\left(-\frac{2}{3} N^w m_w + \frac{2}{3}\frac{T_w}{c^2}\right)\bar{c}^w_{TT}, \tag{14}$$

$$M_{N,\mathrm{kin}}(U) = M_N + \frac{40}{9}\sum_w \frac{T_w}{c^2}\bar{c}^w_{TT} + \sum_w\left(\frac{2}{3} N^w m_w + \frac{34}{9}\frac{T_w}{c^2}\right)\bar{c}^w_{TT}\frac{U}{c^2}. \tag{15}$$

Two crucial conclusions follow directly from Eqs. (14)–(15):
1. **Exact recovery of Hohensee–Müller–Wiringa (HMW) gravitational mass**: Eq. (14) reproduces Eq. (7) of `arXiv:1308.2936` verbatim. In the nonrelativistic truncation of `arXiv:1308.2936`, where $O(V^2 u^2 \bar{c}^w_{TT})$ boost-stress terms in Eq. (15) are dropped, one obtains
   $$\beta_N^{\mathrm{HMW}} = \sum_w\left(-\frac{2}{3}\frac{N^w m_w}{M_N} + \frac{2}{3}\frac{T_w}{M_N c^2}\right)\bar{c}^w_{TT}, \qquad \kappa_M^{w,\mathrm{NR}} \equiv \frac{1}{M_N}\frac{\partial M_{N,\mathrm{kin}}}{\partial(\bar{c}^w_{TT} U/c^2)}\Bigg|_{\mathrm{NR}} = +\frac{2}{3}\frac{N^w m_w - T_w/c^2}{M_N}. \tag{16}$$
2. **Covariant boost-stress modification and exact $\kappa_M = -\beta_N$ duality**: Retaining the $O(V^2 u^2 \bar{c}^w_{TT})$ kinetic-stress boost in Eq. (15) shifts both the $U=0$ inertial mass by $+\frac{40}{9}\frac{T_w}{c^2}\bar{c}^w_{TT}$ and its gravitational gradient by $+\frac{34}{9}\frac{T_w}{c^2}\bar{c}^w_{TT}\frac{U}{c^2}$, yielding
   $$\beta_N^{\mathrm{cov}} = \frac{M_{N,\mathrm{grav}}}{M_{N,\mathrm{kin}}(0)} - 1 = \sum_w\left(-\frac{2}{3}\frac{N^w m_w}{M_N} - \frac{34}{9}\frac{T_w}{M_N c^2}\right)\bar{c}^w_{TT}, \qquad \kappa_M^{w,\mathrm{cov}} = +\frac{2}{3}\frac{N^w m_w}{M_N} + \frac{34}{9}\frac{T_w}{M_N c^2}. \tag{17}$$
   Remarkably, the exact duality $\kappa_M^w = -\beta_N^{(w)}$ holds in **both** frameworks (generalizing the free-particle identity $\kappa_M^{\mathrm{free}} = +\frac{2}{3} = -\beta^{\mathrm{free}}$). Because $T_w/(M_N c^2) \approx 0.009\text{--}0.013$, the HMW and covariant recoil coefficients $\kappa_M^w$ differ by $\sim 6\text{--}10\%$, which we include explicitly in our Channel 1 uncertainty budget (while reporting both HMW and covariant values for bulk $\beta_{\mathrm{Earth}}$ in Section 6).

---

## 3. Channel 1: Nuclear Recoil / Mass Shift (NMS + SMS)

In the standard atomic isotope-shift parametrization (verified to share identical sign conventions across `arXiv:2201.03578`, `arXiv:1706.09104`, `arXiv:1907.06746`, `arXiv:2402.09643`, and `arXiv:2510.15592`), the transition frequency of an atom with finite nuclear mass $M_N$ and mean-square nuclear charge radius $\langle r_c^2\rangle$ is

$$\nu(M_N, \langle r_c^2\rangle) = \nu_\infty + \frac{K_{\mathrm{MS}}}{M_N} + F_{\mathrm{FS}}\langle r_c^2\rangle, \qquad K_{\mathrm{MS}} = K_{\mathrm{NMS}} + K_{\mathrm{SMS}}, \tag{18}$$

where the normal mass shift (NMS) is $K_{\mathrm{NMS}} \approx -\nu\, m_e = -\nu / 1822.888\,\mathrm{GHz\cdot u}$ (via the nonrelativistic virial theorem) and $K_{\mathrm{SMS}}$ is the two-body specific mass shift $\frac{1}{M_N}\sum_{i<j}\mathbf{p}_i\cdot\mathbf{p}_j$.

Under a gravitational potential $U$, the nuclear center-of-mass inertial mass shifts as $\delta M_N/M_N = \sum_{w=p,n}\kappa_M^w\,\bar{c}^w_{TT}(U/c^2)$, shifting the local transition frequency by $\delta\nu_{\mathrm{local}}^{\mathrm{MS}}/\nu = -(K_{\mathrm{MS}}/(\nu M_N))(\delta M_N/M_N)$. By Eq. (11), Channel 1 contributes

$$\xi_{\mathrm{MS}}^{(w)} = +\frac{K_{\mathrm{MS}}}{\nu M_N}\,\kappa_M^w, \qquad R_{\mathrm{MS}}^{(w)} = -\frac{3}{2}\frac{K_{\mathrm{MS}}}{\nu M_N}\,\kappa_M^w. \tag{19}$$

**Exact hydrogenic check**: Setting $K_{\mathrm{MS}} = K_{\mathrm{NMS}} = -\nu m_e$ and $\kappa_M^p = +\frac{2}{3}$ (free proton) gives $\xi_{\mathrm{MS}}^{(p)} = -\frac{2}{3}\frac{m_e}{m_p}$ and $R_{\mathrm{MS}}^{(p)} = +\frac{m_e}{m_p}$, reproducing Eq. (3) and `arXiv:1006.4106` Eq. (201) identically.

Table 1 lists the verified atomic mass-shift and field-shift constants from opened primary sources used throughout our evaluation.

| Clock transition | $\nu$ (THz) | $M_N$ (u) | $r_c^{\mathrm{exp}}$ (fm) | $R_e$ | $K_{\mathrm{MS}}$ ($\mathrm{GHz\cdot u}$) | $F_{\mathrm{FS}}$ ($\mathrm{GHz/fm}^2$) | Primary opened sources |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $^{171}\mathrm{Yb}^+$ E2 ($^2S_{1/2}\!\to\!{}^2D_{3/2}$) | $688.359$ | $170.936$ | $5.291$ | $+1.48$ | $-1150 \pm 500$ | $-16.5 \pm 1.5$ | `1608.06050`, `2111.01429`, `2201.03578`, `2301.10784` |
| $^{171}\mathrm{Yb}^+$ E3 ($^2S_{1/2}\!\to\!{}^2F_{7/2}$) | $642.121$ | $170.936$ | $5.291$ | $-1.90$ | $+8530 \pm 1100$ | $+38.0 \pm 3.8$ | `1608.06050`, `2201.03578`, `2301.10784` |
| $^{87}\mathrm{Sr}$ ($^1S_0\!\to\!{}^3P_0$) | $429.228$ | $86.909$ | $4.224$ | $+1.03$ | $-425 \pm 100$ | $-1.032 \pm 0.080$ | `1608.06050`, `1907.06746`, `2510.15592` |
| $^{27}\mathrm{Al}^+$ ($^1S_0\!\to\!{}^3P_0$) | $1121.015$ | $26.982$ | $3.061$ | $+1.00$ | $-1530 \pm 180$ | $-0.197 \pm 0.015$ | `1608.06050`, `1706.09104`, `2402.09643` |
| $^{199}\mathrm{Hg}^+$ ($^2S_{1/2}\!\to\!{}^2D_{5/2}$) | $1064.722$ | $198.968$ | $5.447$ | $+0.20$ | $-600 \pm 4000$ | $+85.5 \pm 8.5$ | `1608.06050`, `2402.09643` |

*Notes on atomic inputs*:
- For $^{171}\mathrm{Yb}^+$ E3, the mass-shift constant is anchored by the ultra-precise experimental King-plot slope $f_{\gamma\beta}^{\mathrm{exp}} = F_{\mathrm{E3}}/F_{\mathrm{E2}} = -2.1962536(14)$ and intercept $K_{\gamma\beta}^{\mathrm{exp}} = K_{\mathrm{E3}} - f_{\gamma\beta}^{\mathrm{exp}} K_{\mathrm{E2}} = +6001.679(38)\,\mathrm{GHz\cdot u}$ [`arXiv:2201.03578`]. With $K_{\mathrm{E2}} = -1150 \pm 500\,\mathrm{GHz\cdot u}$ (spanning GRASP $-1638.5$ and AMBiT $-661$), this pins $K_{\mathrm{E3}} = +8530 \pm 1100\,\mathrm{GHz\cdot u}$—a huge positive SMS that flips the sign and enhances recoil by $24\times$ over NMS alone ($K_{\mathrm{NMS}} = -352.3\,\mathrm{GHz\cdot u}$). For the E3–E2 difference (Section 7), we propagate $f_{\gamma\beta}^{\mathrm{exp}}$ and $K_{\gamma\beta}^{\mathrm{exp}}$ with exact correlation, yielding $\Delta(F\langle r_c^2\rangle/\nu) = +2.36\times 10^{-3}$, in exact agreement with Banerjee et al. [`arXiv:2301.10784`, $K_{\mathrm{E3,E2}} = 2.4\times 10^{-3}$].
- For $^{87}\mathrm{Sr}$, the experimental King-plot ratio $F_{698}/F_{689} = 0.998(2)$ [`arXiv:1907.06746`] combined with $F_{689} = -1.034(24)\,\mathrm{GHz/fm}^2$ [`arXiv:2510.15592`] pins $F_{\mathrm{FS}} = -1.032 \pm 0.080\,\mathrm{GHz/fm}^2$ (bracketed by MCDF $-0.812$ and FSRCC $-1.260$). Direct verification against the measured $^{88}\mathrm{Sr}\text{--}^{84}\mathrm{Sr}$ ($+349.656\,\mathrm{MHz}$) and $^{88}\mathrm{Sr}\text{--}^{86}\mathrm{Sr}$ ($+162.939\,\mathrm{MHz}$) clock isotope shifts [`arXiv:1907.06746`] confirms $K_{\mathrm{MS}} = -425 \pm 100\,\mathrm{GHz\cdot u}$ in our convention (negative, same sign as $K_{\mathrm{NMS}} = -235.5\,\mathrm{GHz\cdot u}$ and $F_{\mathrm{FS}}$).
- For $^{27}\mathrm{Al}^+$, $K_{\mathrm{MS}} = -1530 \pm 180\,\mathrm{GHz\cdot u}$ [`arXiv:2402.09643`, `arXiv:1706.09104`] and $F_{\mathrm{FS}} = -0.197 \pm 0.015\,\mathrm{GHz/fm}^2$ (from the $^3P_1$ value $-0.1971(59)\,\mathrm{GHz/fm}^2$ in `arXiv:1706.09104` with conservative $\pm 7.5\%$ fine-structure/correlation envelope).
- For $^{199}\mathrm{Hg}^+$, $F_{\mathrm{FS}} = +85.5 \pm 8.5\,\mathrm{GHz/fm}^2$ [`arXiv:2402.09643`, CIPT]; even an ultra-conservative SMS uncertainty $\pm 4000\,\mathrm{GHz\cdot u}$ around $K_{\mathrm{NMS}} = -584\,\mathrm{GHz\cdot u}$ contributes $<2\%$ relative to the giant field shift.

---

## 4. Channel 2: Nuclear Charge-Radius Field Shift Across Three Nuclear Models

In the nuclear many-body Hamiltonian $H_N = \sum_{i\in p} \frac{p_i^2}{2 m_{\mathrm{kin},p}(U)} + \sum_{j\in n} \frac{p_j^2}{2 m_{\mathrm{kin},n}(U)} + V_{NN} + V_{\mathrm{Coul}}$, the gravitational rescaling of bound nucleon kinetic masses (Eq. (7)),

$$\frac{\delta m_{\mathrm{kin},w}}{m_w} = +\frac{2}{3}\bar{c}^w_{TT}\frac{U}{c^2}, \tag{20}$$

alters the balance between outward nucleon Fermi kinetic pressure and inward nuclear attraction, shifting the equilibrium nuclear mean-square charge radius $\langle r_c^2\rangle$! Defining the dimensionless nuclear charge-radius mass sensitivities

$$S_r^p \equiv \frac{\partial \ln\langle r_c^2\rangle}{\partial \ln m_p}, \qquad S_r^n \equiv \frac{\partial \ln\langle r_c^2\rangle}{\partial \ln m_n} \qquad (S_r^p, S_r^n < 0), \tag{21}$$

we obtain $\frac{\delta\langle r_c^2\rangle}{\langle r_c^2\rangle} = \frac{2}{3}(S_r^p \bar{c}^p_{TT} + S_r^n \bar{c}^n_{TT})\frac{U}{c^2}$, and by Eqs. (11) and (18), Channel 2 contributes

$$\xi_{\mathrm{FS}}^{(w)} = -\frac{2}{3}\frac{F_{\mathrm{FS}}\langle r_c^2\rangle}{\nu}\,S_r^w, \qquad R_{\mathrm{FS}}^{(w)} = +\frac{F_{\mathrm{FS}}\langle r_c^2\rangle}{\nu}\,S_r^w. \tag{22}$$

Sign check: for $^{171}\mathrm{Yb}^+$ E3 ($F_{\mathrm{FS}} > 0$) and $\bar{c}^p_{TT} > 0$, increasing $U > 0$ increases $m_{\mathrm{kin},p}$, shrinking the nucleus ($S_r^p < 0 \implies \delta\langle r_c^2\rangle < 0$), which lowers $\nu_{\mathrm{local}}$ and increases the gravitational redshift ($\xi_{\mathrm{FS}}^{(p)} > 0$), matching Eq. (22).

Because $S_r^p$ and $S_r^n$ are genuine nuclear-structure observables, we evaluate them with three independent nuclear models implemented from scratch in `verify_all.py`.

### 4.1 Model 1: Fixed Spherical Woods–Saxon Shell Model (Entry Point & HMW Benchmark)

We first solve the spherical Woods–Saxon + spin-orbit + uniform-sphere Coulomb radial Schrödinger equation using the universal parametrization of Schwierz, Wiedenhöver & Volya [`arXiv:0709.3525`] and Hohensee, Müller & Wiringa [`arXiv:1308.2936`, Eqs. (14)–(17)]: $V_0 = 52.06\,\mathrm{MeV}$, $\kappa = 0.639$, $R_0 = 1.26 A^{1/3}\,\mathrm{fm}$, $R_{\mathrm{SO}} = 1.16 A^{1/3}\,\mathrm{fm}$, $a = 0.662\,\mathrm{fm}$, $\lambda_{\mathrm{SO}} = 24.1$, and exact nuclear charge radius $\langle r_c^2\rangle = \langle r_p^2\rangle + r_p^2 + \frac{N}{Z} r_n^2 + \frac{3}{4}(\hbar/m_p c)^2$ with $r_p = 0.8414\,\mathrm{fm}$, $r_n^2 = -0.1161\,\mathrm{fm}^2$.

- **Benchmark**: For $^{208}\mathrm{Pb}$, the solver reproduces the experimental single-particle energies across the magic shell gap to $<0.8\,\mathrm{MeV}$: proton $3s_{1/2} = -8.12\,\mathrm{MeV}$ (exp $-8.01$), $1h_{9/2} = -4.53\,\mathrm{MeV}$ (exp $-3.80$); neutron $3p_{1/2} = -7.82\,\mathrm{MeV}$ (exp $-7.37$), $2g_{9/2} = -3.96\,\mathrm{MeV}$ (exp $-3.94$).
- **Results and Structural Limitation**: Varying $m_p \to m_p(1\pm\epsilon)$ in the fixed potential gives $S_r^{p,\mathrm{WS}} = -0.5275$ ($^{27}\mathrm{Al}$), $-0.3721$ ($^{87}\mathrm{Sr}$), $-0.2978$ ($^{133}\mathrm{Cs}$), $-0.2733$ ($^{171}\mathrm{Yb}$), $-0.2523$ ($^{199}\mathrm{Hg}$), and $-0.2480$ ($^{208}\mathrm{Pb}$). Crucially, however, in any **fixed** external Woods–Saxon potential, the proton potential has zero dependence on the neutron density, forcing
  $$S_r^{n,\mathrm{WS}} \equiv 0 \quad (\text{unphysical artifact of non-self-consistent mean field}). \tag{23}$$
  In a real nucleus, contracting the neutron distribution deepens the strong proton-neutron symmetry attraction and pulls the protons inward, generating an $O(1)$ neutron sensitivity $S_r^n \approx (0.35\text{--}0.93)\,S_r^p$. Capturing this self-consistent proton-neutron feedback requires self-consistent nuclear density functional theory.

### 4.2 Model 2: Self-Consistent Spherical Skyrme–Hartree–Fock Across 12 Calibrated EDFs

We solve the coupled radial self-consistent Skyrme–Hartree–Fock (SHF) equations in the equal-filling approximation using a density-mixed DIIS solver with exact discrete-operator kinetic evaluation across **12 calibrated Skyrme energy density functionals**: the classic benchmarks `SLy4`, `SkM*`, `SkP`, the modern precision fits `SV-min` and `SV-bas`, and the systematic nuclear-matter variation series of Klüpfel, Reinhard, Bürvenich & Maruhn [`arXiv:0804.3385`, Table V]—varying incompressibility (`SV-K218`, `SV-K241`), effective mass (`SV-mas07`, `SV-mas10`), and symmetry energy (`SV-sym28`, `SV-sym34`)—plus the stiff historical control `SIII` ($K_\infty = 355.4\,\mathrm{MeV}$).

All 12 functionals reproduce their exact published nuclear-matter saturation properties ($\rho_0, E/A, K_\infty, m^*/m, J, L$) and doubly-magic benchmarks (`verify_all.py`, Module 3): e.g., for $^{208}\mathrm{Pb}$, `SLy4` yields $E = -1637.29\,\mathrm{MeV}$ (exp $-1636.43$, $0.05\%$) and $r_c = 5.508\,\mathrm{fm}$ (exp $5.501$, $0.13\%$). On every single nucleus and functional, we verify:
- **Exact Hellmann–Feynman theorem**: $|\partial E_{\mathrm{tot}}/\partial\ln m_w + T_w^{\mathrm{cm}}|/T_w^{\mathrm{cm}} < 3\times 10^{-3}$ (typically $10^{-5}\text{--}3\times 10^{-4}$).
- **Numerical & spin-orbit systematics on $^{171}\mathrm{Yb}$ (`SLy4`)**: radial grid convergence $N=180 \to 300$ gives $|\Delta S_r| = 9.3\times 10^{-5}$; step-size check $\epsilon = 5\times 10^{-4} \to 2\times 10^{-4}$ gives $|\Delta S_r| = 7.4\times 10^{-5}$; rescaling the spin-orbit coupling $W_0 \propto m_w^{-2}$ shifts $S_r^p$ by $2.9\%$ and $S_r^n$ by $4.5\%$.

Table 2 summarizes the 11-functional calibrated modern SHF ensemble (`SLy4`, `SkM*`, `SkP`, `SV-min`, `SV-bas`, `SV-K218`, `SV-K241`, `SV-mas07`, `SV-mas10`, `SV-sym28`, `SV-sym34`) for all five clock nuclei and $^{133}\mathrm{Cs}$ (alongside Woods–Saxon $S_r^p$ for direct comparison).

| Nucleus | $r_c^{\mathrm{SHF}}$ (exp) [fm] | $T_p^{\mathrm{bare}}$ (MeV) | $T_n^{\mathrm{bare}}$ (MeV) | $S_r^{p,\mathrm{WS}}$ | $S_r^{p,\mathrm{SHF}}$ (11 EDFs) | $S_r^{n,\mathrm{SHF}}$ (11 EDFs) | $S_r^{\mathrm{tot}}$ | $S_r^p / S_r^n$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $^{27}\mathrm{Al}$ | $3.071$ ($3.061$) | $229.4 \pm 3.1$ | $255.5 \pm 2.9$ | $-0.5275$ | $-0.4014 \pm 0.0146$ | $-0.1383 \pm 0.0099$ | $-0.5397$ | $2.90$ |
| $^{87}\mathrm{Sr}$ | $4.224$ ($4.224$) | $638.5 \pm 6.2$ | $942.6 \pm 7.7$ | $-0.3721$ | $-0.2911 \pm 0.0115$ | $-0.1741 \pm 0.0104$ | $-0.4652$ | $1.67$ |
| $^{133}\mathrm{Cs}$ | $4.791$ ($4.804$) | $929.2 \pm 8.2$ | $1533.5 \pm 13.4$ | $-0.2978$ | $-0.2700 \pm 0.0163$ | $-0.1951 \pm 0.0121$ | $-0.4651$ | $1.38$ |
| $^{171}\mathrm{Yb}$ | $5.207^*$ ($5.291$) | $1155.4 \pm 18.1$ | $1983.2 \pm 20.4$ | $-0.2733$ | $-0.2590 \pm 0.0112$ | $-0.2069 \pm 0.0120$ | $-0.4659$ | $1.25$ |
| $^{199}\mathrm{Hg}$ | $5.442$ ($5.447$) | $1341.2 \pm 9.2$ | $2430.4 \pm 22.3$ | $-0.2523$ | $-0.2505 \pm 0.0120$ | $-0.2332 \pm 0.0151$ | $-0.4837$ | $1.07$ |
| $^{208}\mathrm{Pb}$ (`SLy4`) | $5.508$ ($5.501$) | $1343.8$ | $2542.0$ | $-0.2480$ | $-0.2451$ | $-0.2187$ | $-0.4638$ | $1.12$ |

$^*$For deformed $^{171}\mathrm{Yb}$ ($\beta_2 \approx 0.32$ [`arXiv:2111.01429`]), the quadrupole volume-conserving enhancement $\langle r_c^2\rangle_{\mathrm{def}}/\langle r_c^2\rangle_{\mathrm{sph}} = 1 + \frac{5}{4\pi}\beta_2^2 = 1.0407$ brings the SHF charge radius from $5.207\,\mathrm{fm}$ to $5.312\,\mathrm{fm}$ (within $0.4\%$ of $5.291\,\mathrm{fm}$).

Remarkably, across all 11 modern EDFs, the relative EDF spread on $S_r^p$ and $S_r^n$ is only **$4\text{--}7\%$**, and the total isoscalar sensitivity stays nearly universal at $S_r^{\mathrm{tot}} = S_r^p + S_r^n \approx -0.465\text{ to }-0.484$ for all medium-to-heavy nuclei ($A \ge 87$). Moreover, self-consistent $pn$ drag makes $S_r^n$ grow smoothly from $34\%$ of $S_r^p$ in $^{27}\mathrm{Al}$ to $80\%$ in $^{171}\mathrm{Yb}$ and $93\%$ in $^{199}\mathrm{Hg}$!

### 4.3 Model 3: Analytical Breathing-Mode Incompressibility Scaling, Deformation, and Short-Range Correlations (SRC)

Why is $S_r^{\mathrm{tot}}$ so tightly constrained across modern EDFs? Consider a uniform breathing-mode dilation $\mathbf{r}_i \to \lambda\mathbf{r}_i$ of the nuclear ground state about equilibrium ($\lambda = 1$). By definition of the finite-nucleus monopole incompressibility $K_A$, the nuclear energy expands as $E(\lambda) = E_0 + \frac{1}{2} A K_A (\lambda - 1)^2$, while the bare nucleon kinetic energy scales as $T(\lambda) = T_{\mathrm{bare}}/\lambda^2$ ($dT/d\lambda|_{\lambda=1} = -2 T_{\mathrm{bare}}$). Increasing all nucleon masses $m_N \to m_N(1+\epsilon)$ perturbs the energy by $\delta E(\lambda) = -\epsilon\,T(\lambda)$, shifting the equilibrium radius by $A K_A\,\delta\lambda = -2 T_{\mathrm{bare}}\epsilon$. Since $\langle r_c^2\rangle \propto \lambda^2$, we obtain the exact macroscopic identity

$$S_r^p + S_r^n = \frac{\partial\ln\langle r_c^2\rangle}{\partial\ln m_N} = -\frac{4\,(T_{\mathrm{bare}}/A)}{K_A}. \tag{24}$$

Testing Eq. (24) directly on our systematic $^{208}\mathrm{Pb}$ Skyrme scan (`verify_all.py`, Module 4) confirms exact inverse-$K_\infty$ scaling:
- `SV-K218` ($K_\infty = 218.2\,\mathrm{MeV}$): $S_r^{\mathrm{tot}} = -0.4850 \implies K_A^{\mathrm{eff}} = 155.4\,\mathrm{MeV}$ ($K_A^{\mathrm{eff}}/K_\infty = 0.712$),
- `SV-bas` ($K_\infty = 233.4\,\mathrm{MeV}$): $S_r^{\mathrm{tot}} = -0.4487 \implies K_A^{\mathrm{eff}} = 168.5\,\mathrm{MeV}$ ($K_A^{\mathrm{eff}}/K_\infty = 0.722$),
- `SV-K241` ($K_\infty = 241.1\,\mathrm{MeV}$): $S_r^{\mathrm{tot}} = -0.4323 \implies K_A^{\mathrm{eff}} = 175.1\,\mathrm{MeV}$ ($K_A^{\mathrm{eff}}/K_\infty = 0.726$),
- `SIII` ($K_\infty = 355.4\,\mathrm{MeV}$): $S_r^{\mathrm{tot}} = -0.2701 \implies K_A^{\mathrm{eff}} = 275.0\,\mathrm{MeV}$ ($K_A^{\mathrm{eff}}/K_\infty = 0.774$).

Meanwhile, varying the nucleon effective mass across the entire physical range $m^*/m = 0.70 \to 1.00$ (`SV-mas07` vs `SV-mas10`) changes $S_r^{\mathrm{tot}}$ by only **$2.16\%$**, proving that $S_r^{\mathrm{tot}}$ is controlled robustly by the experimentally well-known giant monopole resonance incompressibility $K_\infty \approx 230 \pm 15\,\mathrm{MeV}$ and bare kinetic energy $T_{\mathrm{bare}}/A$.

Two beyond-spherical-mean-field nuclear effects must be accounted for explicitly:
1. **Quadrupole deformation ($\beta_2$)**: For strongly deformed $^{171}\mathrm{Yb}$ ($\beta_2 \approx 0.32$), we add a conservative $\pm 10\%$ nuclear-structure uncertainty in quadrature with the $4\text{--}6\%$ EDF spread on $S_r^{p,n}$ ($\pm 7\%$ for transitional $^{199}\mathrm{Hg}$ with $\beta_2 \approx 0.094$ [`arXiv:2510.18514`], $\pm 6\%$ for near-spherical $^{87}\mathrm{Sr}, ^{27}\mathrm{Al}$).
2. **Short-Range Correlations (SRC) Beyond Mean Field**: In `verify_all.py` (Module 2), comparing our Woods–Saxon kinetic energies against the *ab initio* Green's Function Monte Carlo (GFMC) values in Table I of Hohensee, Müller & Wiringa [`arXiv:1308.2936`] for $^{6,7}\mathrm{Li}, ^{9}\mathrm{Be}, ^{10}\mathrm{B}, ^{12}\mathrm{C}$ reveals a mean ratio $T^{\mathrm{GFMC}}/T^{\mathrm{WS}} = 1.74$ (increasing from $1.44$ in $^6\mathrm{Li}$ to $2.05$ in $^{12}\mathrm{C}$). This enhancement arises from high-momentum tensor-dominated $pn$ short-range correlated pairs, whose local kinetic energy scales with nuclear density as $T_{\mathrm{SRC}} \propto \rho \propto \lambda^{-3}$ ($dT_{\mathrm{SRC}}/d\lambda = -3 T_{\mathrm{SRC}}$). Consequently, SRC increases the numerator of Eq. (24) relative to mean-field SHF, enhancing $|S_r^{p,n}|$ by an estimated factor of **$1.3\text{--}1.8\times$** (and pulling $S_r^p/S_r^n$ even closer to unity because SRC pairs are predominantly $pn$). Crucially, because SRC acts in the **same direction** (increasing $|S_r^{p,n}|$), our self-consistent mean-field SHF values provide a **rigorous, conservative sensitivity floor** for setting experimental upper bounds on $|\bar{c}^p_{TT}|$ and $|\bar{c}^n_{TT}|$.

---

## 5. Channel 3: Residual Hyperfine Shifts vs $^{133}\mathrm{Cs}$ Microwave Hyperfine Control

For any optical clock operating on a specific hyperfine component $|F_{\mathrm{gnd}}\rangle \to |F_{\mathrm{exc}}\rangle$, the transition frequency differs from the fine-structure center of gravity $\nu_{\mathrm{c.g.}}$ by $\Delta\nu_{\mathrm{HFS}} = E_{\mathrm{HFS}}(F_{\mathrm{exc}}) - E_{\mathrm{HFS}}(F_{\mathrm{gnd}})$. Writing $\frac{\partial\ln|\mu_I|}{\partial(\bar{c}^w_{TT} U/c^2)} \equiv -\zeta_\mu^w$, Channel 3 contributes

$$\xi_{\mathrm{HFS}}^{(w)} = \frac{\Delta\nu_{\mathrm{HFS}}}{\nu}\,\zeta_\mu^w. \tag{25}$$

- **Exact vanishing in $J=0\to 0$ clocks ($^{87}\mathrm{Sr}$, $^{27}\mathrm{Al}^+$)**: First-order hyperfine splittings vanish identically ($\Delta\nu_{\mathrm{HFS}} = 0$); second-order hyperfine quenching mixes $^3P_1$ at the $\sim 10^{-15}$ fractional level, giving $|\xi_{\mathrm{HFS}}^{(w)}| < 10^{-14}$.
- **Subleading $10^{-5}$ effect in $^{171}\mathrm{Yb}^+$ and $^{199}\mathrm{Hg}^+$**:
  - $^{171}\mathrm{Yb}^+$ ($I=1/2$, odd $3p_{1/2}$ neutron, $\mu = +0.4937\,\mu_N$): $A(^2S_{1/2}) = +12.6428\,\mathrm{GHz}$ ($E(F=0) = -9.482\,\mathrm{GHz}$), $A(^2D_{3/2}) = +0.430\,\mathrm{GHz}$ ($E(F=2) = +0.323\,\mathrm{GHz}$), $A(^2F_{7/2}) = +0.905\,\mathrm{GHz}$ ($E(F=3) = -2.036\,\mathrm{GHz}$), giving $\Delta\nu_{\mathrm{HFS}}/\nu = +1.424\times 10^{-5}$ (E2) and $+1.160\times 10^{-5}$ (E3). In the E3–E2 difference, the large ground-state splitting cancels $85\%$, leaving $\Delta(\Delta\nu_{\mathrm{HFS}}/\nu) = -2.65\times 10^{-6}$—more than $100\times$ smaller than Channel 2!
  - $^{199}\mathrm{Hg}^+$ ($I=1/2$, odd $3p_{1/2}$ neutron, $\mu = +0.5059\,\mu_N$): $A(^2S_{1/2}) = +40.5073\,\mathrm{GHz}$ ($E(F=0) = -30.380\,\mathrm{GHz}$), $A(^2D_{5/2}) = +0.986\,\mathrm{GHz}$ ($E(F=2) = -1.726\,\mathrm{GHz}$), giving $\Delta\nu_{\mathrm{HFS}}/\nu = +2.691\times 10^{-5}$ ($15\times$ smaller than Channel 2).
  - Allowing the full conservative minimal-SME Dirac-to-Pauli range $\zeta_\mu^p = 0.0 \pm 0.4$ and $\zeta_\mu^n = +1.0 \pm 1.0$ (spanning minimal Dirac $0$ to bare Pauli $+2$, Eq. (9)) for these odd-neutron nuclei shows that Channel 3 never exceeds $7\%$ of Channel 2 (and can be eliminated altogether by interrogating hyperfine-averaged transition centers).
- **Direct Contrast with $^{133}\mathrm{Cs}$ Microwave HFS Control ($9.1926\,\mathrm{GHz}$, $R_e = +2.89$, $\xi_e = -1.927$)**:
  Here $\Delta\nu_{\mathrm{HFS}}/\nu \equiv 1$, so $\xi_{\mathrm{Cs}}^{(w)} = \zeta_\mu^w = O(1)$. For $^{133}\mathrm{Cs}$ ($I = 7/2^+$, odd $1g_{7/2}$ proton, $\mu_{\mathrm{exp}} = +2.5820\,\mu_N$), the exact Schmidt decomposition ($j = \ell - 1/2$, $\ell = 4$) gives $\mu_{\mathrm{orb},p} = +\frac{35}{9}\mu_N = +3.889\,\mu_N$, $\mu_{\mathrm{Dirac},p} = -\frac{7}{9}\mu_N = -0.778\,\mu_N$ (sum $+3.111\,\mu_N$), and $\mu_{\mathrm{Pauli},p} = -\frac{7}{9}\kappa_p \mu_N = -1.394\,\mu_N$ (total Schmidt $+1.717\,\mu_N$; $+0.865\,\mu_N$ arises from core polarization / meson-exchange currents, just as SCRMF core polarization induces neutron sensitivity in Pihan-Le Bars et al. [`arXiv:1612.07390`]). Applying Eq. (7) alone yields $\xi_{\mathrm{Cs}}^p = +0.667$ (magneton scaling) or $+0.803$ (orbital+Dirac), whereas adding the bare Pauli scaling Eq. (9) flips it to $\xi_{\mathrm{Cs}}^p = -0.277$! This proves two critical facts: (i) $O(1)$ nucleon sensitivity is unique to hyperfine transitions and **absent** in optical clocks; (ii) even for $^{133}\mathrm{Cs}$ itself, Qin et al.'s bulk mass-fraction weight $\frac{2}{3}(55/133)\bar{c}^p_{TT} + \frac{2}{3}(78/133)\bar{c}^n_{TT}$ is physically incorrect because $\mu_{\mathrm{Cs}}$ is governed by valence orbital/spin structure and hadronic Pauli couplings, not $Z/A$ and $N/A$.

---

## 6. Master Table of Nucleon Response Factors and Bulk Free-Fall Parameters

Combining Channels 1, 2, and 3 from `verify_all.py` (Module 5), Table 3 presents the complete transition-level sensitivity decomposition $(\xi_e, \xi_p, \xi_n)$ and equivalent $(R_e, R_p, R_n)$ (mean-field SHF baseline with full quadrature-propagated atomic, nuclear EDF, deformation, recoil-frame, and residual HFS uncertainties).

| Clock | $\xi_e$ ($R_e$) | $\xi_p^{\mathrm{MS}}$ | $\xi_p^{\mathrm{FS}}$ | $\xi_p^{\mathrm{tot}}$ | $\xi_n^{\mathrm{MS}}$ | $\xi_n^{\mathrm{FS}}$ | $\xi_n^{\mathrm{HFS}}$ | $\xi_n^{\mathrm{tot}}$ | $R_p^{\mathrm{tot}}$ | $R_n^{\mathrm{tot}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $^{171}\mathrm{Yb}^+$ E2 | $-0.987$ ($+1.48$) | $-2.64\times 10^{-6}$ | $-1.16\times 10^{-4}$ | $-1.19(17)\times 10^{-4}$ | $-3.80\times 10^{-6}$ | $-9.25\times 10^{-5}$ | $+1.42\times 10^{-5}$ | $-8.2(2.0)\times 10^{-5}$ | $+1.78(26)\times 10^{-4}$ | $+1.23(30)\times 10^{-4}$ |
| $^{171}\mathrm{Yb}^+$ E3 | $+1.267$ ($-1.90$) | $+2.10\times 10^{-5}$ | $+2.86\times 10^{-4}$ | $+3.07(43)\times 10^{-4}$ | $+3.02\times 10^{-5}$ | $+2.28\times 10^{-4}$ | $+1.16\times 10^{-5}$ | $+2.70(37)\times 10^{-4}$ | $-4.61(64)\times 10^{-4}$ | $-4.05(56)\times 10^{-4}$ |
| $^{87}\mathrm{Sr}$ | $-0.687$ ($+1.03$) | $-3.29\times 10^{-6}$ | $-8.32\times 10^{-6}$ | $-1.16(12)\times 10^{-5}$ | $-4.23\times 10^{-6}$ | $-4.98\times 10^{-6}$ | $0$ | $-9.2(1.3)\times 10^{-6}$ | $+1.74(19)\times 10^{-5}$ | $+1.38(19)\times 10^{-5}$ |
| $^{27}\mathrm{Al}^+$ | $-0.667$ ($+1.00$) | $-1.61\times 10^{-5}$ | $-4.41\times 10^{-7}$ | $-1.65(28)\times 10^{-5}$ | $-1.73\times 10^{-5}$ | $-1.52\times 10^{-7}$ | $0$ | $-1.75(31)\times 10^{-5}$ | $+2.47(42)\times 10^{-5}$ | $+2.62(46)\times 10^{-5}$ |
| $^{199}\mathrm{Hg}^+$ | $-0.133$ ($+0.20$) | $-7.51\times 10^{-7}$ | $+3.98\times 10^{-4}$ | $+3.97(53)\times 10^{-4}$ | $-1.11\times 10^{-6}$ | $+3.70\times 10^{-4}$ | $+2.69\times 10^{-5}$ | $+3.96(58)\times 10^{-4}$ | $-5.96(80)\times 10^{-4}$ | $-5.94(87)\times 10^{-4}$ |

*Note*: Proton residual HFS shifts are centered at $\xi_p^{\mathrm{HFS}} = 0$ with conservative $\pm 0.4|\Delta\nu_{\mathrm{HFS}}/\nu|$ included in $\xi_p^{\mathrm{tot}}$ uncertainties ($\pm 5.7\times 10^{-6}$ E2, $\pm 4.6\times 10^{-6}$ E3, $\pm 1.1\times 10^{-5}$ $^{199}\mathrm{Hg}^+$). Beyond-mean-field SRC pairs are expected to enhance the field-shift channel by a factor of $\sim 1.3\text{--}1.8\times$; the mean-field SHF baseline above is therefore the conservative lower sensitivity for experimental upper bounds.

### Channel 4: Bulk Free-Fall WEP Parameters ($\beta_{\mathrm{Earth}}$ and $\beta_{\mathrm{SiO}_2}$)

Using our Skyrme–HF bound kinetic energies for Earth's dominant constituents ($^{56}\mathrm{Fe}$: $T_p=457.2, T_n=563.2\,\mathrm{MeV}$; $^{16}\mathrm{O}$: $118.5, 120.4$; $^{28}\mathrm{Si}$: $248.3, 253.5$; $^{24}\mathrm{Mg}$: $206.6, 210.7\,\mathrm{MeV}$, average of `SLy4` and `SV-min`), weighted by a standard PREM Earth composition ($35.0\%$ $^{56}\mathrm{Fe}$-core + $32.0\%$ $^{16}\mathrm{O}$ + $17.0\%$ $^{28}\mathrm{Si}$ + $16.0\%$ $^{24}\mathrm{Mg}$) and pure $\mathrm{SiO}_2$ (gravimeter test mass), Table 4 gives the $\bar{c}^w_{TT}$ coefficients of $\beta_A = \sum_w \beta_A^{(w)}\bar{c}^w_{TT} + \frac{2\alpha}{M_A}\sum_w N^w (\bar{a}^w_{\mathrm{eff}})_T$:

| Bulk body | $f_p = \frac{Z m_p}{M}$ | $f_n = \frac{N m_n}{M}$ | $\frac{T_p}{M c^2}$ | $\frac{T_n}{M c^2}$ | $\beta_p^{\mathrm{no\text{-}KE}}$ / $\beta_p^{\mathrm{HMW}}$ / $\beta_p^{\mathrm{cov}}$ | $\beta_n^{\mathrm{no\text{-}KE}}$ / $\beta_n^{\mathrm{HMW}}$ / $\beta_n^{\mathrm{cov}}$ | $\beta_e$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Earth | $0.4914$ | $0.5173$ | $0.0087$ | $0.0095$ | $-0.3276$ / $-0.3218$ / $-0.3605$ | $-0.3449$ / $-0.3385$ / $-0.3809$ | $-1.78\times 10^{-4}$ |
| $\mathrm{SiO}_2$ | $0.5039$ | $0.5046$ | $0.0087$ | $0.0088$ | $-0.3359$ / $-0.3301$ / $-0.3688$ | $-0.3364$ / $-0.3305$ / $-0.3698$ | $-1.83\times 10^{-4}$ |

---

## 7. Quantitative Re-Evaluation of Published Experimental Bounds

Table 5 compares the published maximum-reach bounds from Qin et al. [`arXiv:2503.13564`, Tables I–III] and Tofful et al. [`arXiv:2610.29980`, Eq. (4)] (which our code reproduces verbatim via Eq. (2)) against the true bounds derived from our microscopic sensitivities (Table 3) and bulk free-fall parameters (Table 4).

| Experiment & observable | Published (Qin / NPL–PTB) $\bar{c}^p_{TT}$, $\bar{c}^n_{TT}$ | True microscopic sensitivity ($S_p$, $S_n$) | Re-evaluated $\bar{c}^p_{TT}$ | Re-evaluated $\bar{c}^n_{TT}$ | Physical interpretation |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **NPL–PTB $^{171}\mathrm{Yb}^+$ E3** [`2610.29980`] $\xi_{\mathrm{E3}}-\beta_E = -2.4(2.0)\times 10^{-5}$ | $-3.9(3.2)\times 10^{-5}$, $-3.3(2.7)\times 10^{-5}$ | $+0.3221$, $+0.3388$ (HMW) | $-7.5(6.2)\times 10^{-5}$ ($1.87\times$ weaker) | $-7.1(5.9)\times 10^{-5}$ ($2.19\times$ weaker) | $99.9\%$ bulk $-\beta_{\mathrm{Earth}}$; requires $\alpha(\bar{a}_{\mathrm{eff}})_T = 0$ |
| **RIKEN $^{87}\mathrm{Sr}$ tower** [`2503.13564` T.I] $\xi_{\mathrm{Sr}}-\beta_{\mathrm{SiO}_2} = +1.4(9.1)\times 10^{-5}$ | $+2.3(14.8)\times 10^{-5}$, $+2.0(12.7)\times 10^{-5}$ | $+0.3301$, $+0.3305$ (HMW) | $+4.2(27.6)\times 10^{-5}$ ($1.91\times$ weaker) | $+4.2(27.5)\times 10^{-5}$ ($2.17\times$ weaker) | $99.99\%$ bulk $-\beta_{\mathrm{SiO}_2}$; requires $\alpha(\bar{a}_{\mathrm{eff}})_T = 0$ |
| **European $^{87}\mathrm{Sr}$ network** [`2503.13564` T.III] $\xi_{\mathrm{Sr}}-\beta_E = +3(9)\times 10^{-5}$ | $+5(15)\times 10^{-5}$, $+3(12)\times 10^{-5}$ | $+0.3218$, $+0.3385$ (HMW) | $+9.3(28.0)\times 10^{-5}$ ($1.93\times$ weaker) | $+8.9(26.6)\times 10^{-5}$ ($2.14\times$ weaker) | $99.99\%$ bulk $-\beta_{\mathrm{Earth}}$; requires $\alpha(\bar{a}_{\mathrm{eff}})_T = 0$ |
| **NIST $^{27}\mathrm{Al}^+/^{199}\mathrm{Hg}^+$** [`2503.13564` T.II] $\xi_{\mathrm{Al}}-\xi_{\mathrm{Hg}} = +1.6(3.0)\times 10^{-7}$ | $+3.0(5.7)\times 10^{-6}$, $-3.0(5.7)\times 10^{-6}$ | $-4.14(53)\times 10^{-4}$, $-4.14(58)\times 10^{-4}$ | $-3.9(7.3)\times 10^{-4}$ ($129\times$ weaker) | $-3.9(7.3)\times 10^{-4}$ ($129\times$ weaker) | **Pure $\bar{c}_{TT}$** (zero $\beta_E, \bar{a}_{\mathrm{eff}}$); driven by $^{199}\mathrm{Hg}^+$ FS |
| **PTB $^{171}\mathrm{Yb}^+$ E3/E2** [`2301.03433`] $\xi_{\mathrm{E3}}-\xi_{\mathrm{E2}} = -1.67(2.09)\times 10^{-8}$ | **Zero sensitivity claimed** | $+4.31(60)\times 10^{-4}$, $+3.57(50)\times 10^{-4}$ | **$-3.9(4.8)\times 10^{-5}$** (new!) | **$-4.7(5.8)\times 10^{-5}$** (new!) | **Pure $\bar{c}_{TT}$** (zero $\beta_E, \bar{a}_{\mathrm{eff}}$); conservative MF-SHF floor |

*Remark on remote tests with covariant $\beta_{\mathrm{Earth}}$*: Using Eq. (17) ($\beta_p^{\mathrm{cov}} = -0.3605, \beta_n^{\mathrm{cov}} = -0.3809$) shifts the NPL–PTB bounds slightly to $\bar{c}^p_{TT} = -6.7(5.5)\times 10^{-5}$ and $\bar{c}^n_{TT} = -6.3(5.3)\times 10^{-5}$, still weakened by $1.67\times$ ($p$) and $1.95\times$ ($n$) relative to Eq. (2).

*Remark on optical-vs-$^{133}\mathrm{Cs}$ comparisons* (e.g., Lange et al. [`arXiv:2010.06620`] $^{171}\mathrm{Yb}^+$ E3/Cs giving $\xi_{\mathrm{E3}} - \xi_{\mathrm{Cs}} = -4.2(43.6)\times 10^{-8}$, Schwarz et al. Sr/Cs giving $-1.1(5.2)\times 10^{-7}$): Qin et al. Table II computed a spurious differential sensitivity $\Delta\xi_p(\mathrm{Sr}-\mathrm{Cs}) = \frac{2}{3}(\frac{38}{87} - \frac{55}{133}) = +0.0155$ by subtracting two $O(1)$ hyperfine terms. In reality, $|\xi_{\mathrm{opt}}^{(p,n)}| \sim 10^{-6}\text{--}10^{-4} \ll |\xi_{\mathrm{Cs}}^{(p,n)}| = O(1)$, so optical-vs-Cs comparisons measure $-\xi_{\mathrm{Cs}}^{(p,n)}$ exclusively, whose extraction of $\bar{c}^{p,n}_{TT}$ is limited by the $O(1)$ hadronic Pauli-operator uncertainty identified in Section 5.

By contrast, **co-located all-optical comparisons** with large differential field shifts—especially $^{171}\mathrm{Yb}^+$ E3/E2, $^{199}\mathrm{Hg}^+/^{27}\mathrm{Al}^+$, and $^{171}\mathrm{Yb}^+$ E3/$^{87}\mathrm{Sr}$—provide completely clean, $\beta_{\mathrm{Earth}}$-free, $\bar{a}_{\mathrm{eff}}$-free, and Pauli-moment-free probes of $\bar{c}^p_{TT}$ and $\bar{c}^n_{TT}$, with the PTB $^{171}\mathrm{Yb}^+$ E3/E2 ratio already reaching the $|\bar{c}^{p,n}_{TT}| \lesssim 1.6\text{--}1.9\times 10^{-4}$ ($95\%$ CL) level on a strictly conservative mean-field nuclear baseline.

---

## 8. Verified Primary Sources

All citations and numerical constants in this work were opened and verified directly from their primary arXiv sources:

1. V. A. Kostelecký and J. D. Tasson, *Matter-gravity couplings and Lorentz violation*, Phys. Rev. D **83**, 016013 (2011), https://arxiv.org/abs/1006.4106
2. M. A. Hohensee, H. Müller, and R. B. Wiringa, *Equivalence Principle and Bound Kinetic Energy*, Phys. Rev. Lett. **111**, 151102 (2013), https://arxiv.org/abs/1308.2936
3. V. A. Dzuba and V. V. Flambaum, *Limits on gravitational Einstein equivalence principle violation from monitoring atomic clock frequencies during a year*, Phys. Rev. D **95**, 015019 (2017), https://arxiv.org/abs/1608.06050
4. H. Pihan-Le Bars, C. Guerlin, R. D. Lasseri, J. P. Ebran, Q. G. Bailey, S. Bize, E. Khan, and P. Wolf, *Lorentz-symmetry test at Planck-scale suppression with nucleons in a spin-polarized $^{133}\mathrm{Cs}$ cold atom clock*, Phys. Rev. D **95**, 075026 (2017), https://arxiv.org/abs/1612.07390
5. C.-G. Qin, Y.-J. Tan, X.-Y. Lu, T. Liu, Y.-R. Yang, Q. Li, et al., *Constraints on violation of Lorentz symmetry with clock-comparison redshift experiments*, Phys. Rev. D **111**, 055008 (2025), https://arxiv.org/abs/2503.13564
6. A. Tofful, M. Filzinger, T. Schmidt, et al. (NPL–PTB collaboration), *International atomic clock comparison achieving $5\times 10^{-18}$ uncertainty* (2026), https://arxiv.org/abs/2610.29980
7. N. Schwierz, I. Wiedenhöver, and A. Volya, *Parameterization of the Woods–Saxon Potential for Shell-Model Calculations* (2007), https://arxiv.org/abs/0709.3525
8. P. Klüpfel, P.-G. Reinhard, T. J. Bürvenich, and J. A. Maruhn, *Variations on a theme by Skyrme: A systematic study of adjustments of model parameters*, Phys. Rev. C **79**, 034310 (2009), https://arxiv.org/abs/0804.3385
9. T. Zhang, L. Xie, J. Li, and Z. Lu, *Theoretical study on the hyperfine interaction constants and the isotope shift factors for the $3s^2\,^1S_0 - 3s3p\,^{3,1}P^o_1$ transitions in $\mathrm{Al}^+$* (2017), https://arxiv.org/abs/1706.09104
10. H. Miyake, N. C. Pisenti, P. K. Elgee, A. Sitaram, and G. K. Campbell, *Isotope-shift spectroscopy of the $^{1}S_0 \to {}^{3}P_1$ and $^{1}S_0 \to {}^{3}P_0$ transitions in strontium*, Phys. Rev. Research **1**, 023013 (2019), https://arxiv.org/abs/1907.06746
11. R. Lange et al., *Improved Limits for Violations of Local Position Invariance from Atomic Clock Comparisons*, Phys. Rev. Lett. **126**, 011102 (2021), https://arxiv.org/abs/2010.06620
12. N. L. Figueroa, J. C. Berengut, V. A. Dzuba, V. V. Flambaum, D. Budker, and D. Antypas, *Precision determination of isotope shifts in ytterbium and implications for new physics*, Phys. Rev. Lett. **128**, 073001 (2022), https://arxiv.org/abs/2111.01429
13. J. Hur et al., *Evidence of Two-Source King Plot Nonlinearity in Spectroscopic Search for New Boson*, Phys. Rev. Lett. **128**, 163201 (2022), https://arxiv.org/abs/2201.03578
14. M. Filzinger, S. Dörscher, R. Lange, J. Klose, M. Steinel, E. Benkler, E. Peik, C. Lisdat, and N. Huntemann, *Improved Limits on the Coupling of Ultralight Bosonic Dark Matter to Photons from Optical Atomic Clock Comparisons*, Phys. Rev. Lett. **130**, 253001 (2023), https://arxiv.org/abs/2301.03433
15. A. Banerjee et al., *Oscillating nuclear charge radii as sensors for ultralight dark matter*, Phys. Rev. Lett. **131**, 191801 (2023), https://arxiv.org/abs/2301.10784
16. V. A. Dzuba, V. V. Flambaum, and A. J. Mansour, *Constraints on the Variation of Physical Constants, Equivalence Principle Violation, and a Fifth Force from Atomic Experiments* (2024), https://arxiv.org/abs/2402.09643
17. P. Gakkhar, R. Kumar, D. Angom, and B. K. Mani, *FSRCC two-valence calculations of clock transition properties, dipole polarizability and isotope shifts in Fermionic and Bosonic Sr* (2025), https://arxiv.org/abs/2510.15592
18. T. Groh, F. Affeld, and S. Stellmer, *Probing Nuclear Interactions Through Isotope Shift Spectroscopy of Mercury* (2025), https://arxiv.org/abs/2510.18514
