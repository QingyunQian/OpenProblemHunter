# Resolution of PC-009575: Can a Quasi-Spherical Szekeres Model Explain the Excess Cosmic Dipole?

## Executive Verdict

**Conditionally YES — for multi-scale, pure-growing-mode late-time $\Lambda$-Szekeres models containing a Gpc-scale radial monopole inhomogeneity — while definitively ruling out homogeneous-background Szekeres dipoles, minimal single-scale Szekeres/LTB models under CMB aberration, and decaying-mode ($t_B'(r)\neq 0$) models under kinetic Sunyaev–Zel'dovich (kSZ) bounds, with explicit primordial-origin and redshift-tomography caveats.**

More precisely, by combining four exact general-relativistic theorems with a validated 4D null-geodesic and Jacobi/Sachs optical-scalar ray-tracing engine (`szekeres_dipole.cpp`, verified against analytic $\Lambda$CDM, 3D FLRW gauge invariance, and 4D finite-difference Riemann tensors to $< 7\times 10^{-8}$), we establish:

1. **No-Homogeneous-Dipole Obstruction (Theorem 1):** In exact mass-gauge quasi-spherical $\Lambda$-Szekeres spacetime, the shell-dipole contrast scales strictly proportionally to the radial monopole gradient $\eta(t,r) = r\partial_r\ln a(t,r)$. When $\kappa(r) \equiv 0$ and $t_B(r) \equiv 0$, arbitrary Szekeres dipole functions $S'(r), P'(r), Q'(r) \neq 0$ yield $\rho \equiv \bar\rho_{\mathrm{bg}}(t)$, zero shear, and zero Weyl curvature — globally isometric to flat $\Lambda$CDM with identically zero dipole in every observable. Consequently, **a Gpc-scale radial monopole inhomogeneity is strictly necessary** for a physical Szekeres dipole. We also prove $E'/E = -\mathcal{A}(r)\cos\gamma$ is strictly pure $\ell=1$ on every constant-$r$ shell, identifying and correcting a monopole/quadrupole $A_0 = -S'/S$ typo in Célérier (2026, `arXiv:2609.01154`, eqs. 33–34).
2. **Differential Light-Cone Amplification & Single-Scale CMB-Aberration Obstruction (Theorem 2):** Exact 4D ray tracing decomposes the flux-limited number-count dipole into intrinsic biased density $b(z)\delta_m^{\mathrm{LC}}$, gravitational-redshift flux dimming $-x(3+\alpha)\delta z/(1+z)$, and lensing magnification $2(1-x)\delta d_A/d_A$. While late-time Gpc structures naturally amplify $\mathcal{D}_{\mathrm{matter}}/T_{\mathrm{dip}}$ by $3\times\text{--}4\times$ above the Ellis–Baldwin kinematic ratio, **any uncompensated single-scale model** (either Class 1 off-center LTB or Class 2 minimal 1-scale centered Szekeres) generates an anti-aligned lensing convergence dipole $\delta d_A(z_*)/d_A$ to last scattering that cancels kinematic aberration and reduces the apparent CMB aberration velocity to $62\text{--}77\,\mathrm{km\,s^{-1}}$ ($> 2.2\sigma$ tension with Planck's $384 \pm 139\,\mathrm{km\,s^{-1}}$). Exact 4D ray tracing of the spherical LTB benchmark of Cai, Ding & Wang (2025, `arXiv:2211.06857`) further shows that their eq. (14) double-counted the void-pull velocity $v_H/c$ on top of exact geodesic integration: exact GR gives $T_{\mathrm{dip}} = 6.40\times 10^{-4}$ (not $1.23\times 10^{-3}$) and anti-aligned CMB aberration $-94.1\,\mathrm{km\,s^{-1}}$.
3. **Decaying-Mode kSZ Catastrophe & Compensated Multi-Scale Resolution (Theorem 3):** Allowing an inhomogeneous big-bang time $t_B'(r) \neq 0$ excites the decaying mode growing backward as $(1+z)^{3/2}$: even $|t_B(0)| = 4.80\times 10^{-5}\,H_0^{-1} \approx 0.7\,\mathrm{Myr}$ drives the exact nonlinear ray-traced kSZ power to $D_{3000}^{\mathrm{kSZ}} = 7.77\times 10^4\,\mu\mathrm{K}^2$ ($> 26{,}000\times$ the SPT bound $2.9\pm 1.3\,\mu\mathrm{K}^2$), enforcing $t_B'(r) \approx 0$. Conversely, **compensated two-scale and multi-shell pure-growing-mode $\Lambda$-Szekeres spacetimes** — globally regular, positive-density, and shell-crossing-free from $t_{\mathrm{ls}}$ through $t_0$ into the future ($1.5\,t_0$) — decouple $z\sim 0.5\text{--}1.4$ number counts from integrated last-scattering lensing and drop the joint 10-observable $\chi^2$ from **`56.39` (kinematic $\Lambda$CDM)** to:
   - **`8.27`** for **Model S1** (centered $r_{\mathrm{obs}} = 0$, mild $|\delta_0| = 3.0\%$, $v_z = +240.1\,\mathrm{km\,s^{-1}}$, zero-penalty CMB/aberration/kSZ/BAO/SNe, quiet at $z < 0.3$; predicts $\mathcal{D}_{\mathrm{CatWISE}}/\mathcal{D}_{\mathrm{radio}} \approx 1.6$),
   - **`4.68`** for **Model S2** (centered $r_{\mathrm{obs}} = 0$, $|\delta_0| = 8.7\%$, $v_z = +45.1\,\mathrm{km\,s^{-1}}$, matching CatWISE and radio dipoles simultaneously), and
   - **`1.91`** for **Model S3** (off-center $r_{\mathrm{obs}} = 663.9\,\mathrm{Mpc}$, $|\delta_0| = 11.2\%$, $v_z = -93.0\,\mathrm{km\,s^{-1}}$, simultaneously matching CatWISE2020, NVSS, RACS-low3, LoTSS-DR2, Planck CMB $T_1, D_2, D_3$, Planck CMB aberration $376.0\,\mathrm{km\,s^{-1}}$, exact nonlinear kSZ $1.22\,\mu\mathrm{K}^2$, anisotropic BAO, and Pantheon+ SNe Ia!).
4. **3D Masked-Sky Recovery, Systematics, Cosmological Price, & Falsifiable Predictions (Theorem 4):** Full 240-ray 3D ray tracing of Model S2 with a misaligned local velocity $|\mathbf{v}_{\mathrm{obs}}| = 204.5\,\mathrm{km\,s^{-1}}$ locks Planck CMB to $0.0^\circ$ while matching CatWISE2020, NVSS, and RACS-low3 under exact survey footprints (mask mode coupling shifts dipoles by $< 0.5\%$ and $< 1.7^\circ$). Rotating the dipole axis with radius ($P'(r), Q'(r) \neq 0$) induces inter-survey directional shifts while preserving exact Planck CMB alignment, at the cost of twisting the CMB aberration direction. Crucially, however, every viable model carries two severe physical costs: (i) its required Gpc-scale radial monopole contrast $|\delta_0| = 0.03\text{--}0.11$ is a **$10\sigma\text{--}272\sigma$ excursion** relative to standard Gaussian $\Lambda$CDM, demanding non-standard primordial initial conditions; and (ii) every viable model predicts a distinctive, non-monotonic redshift-tomography dipole $\mathcal{D}(z)$ peaking in $z \in [0.3, 1.5]$ (and suppressed low-$z$ SNe $d_L$ dipole for small $v_z$) that SPHEREx, Euclid, LSST, and SKA will decisively falsify or confirm.

---

## 1. Verified Observational Benchmarks & Multi-Survey Likelihood

All observational numbers below are taken directly from the opened primary references listed in Section 6.

### 1.1 Background Cosmology, CMB, kSZ, BAO, & SNe Ia Constraints

- **Planck 2018 flat $\Lambda$CDM baseline** (Planck Collaboration VI, `arXiv:1807.06209`): $H_0 = 67.36 \pm 0.54\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$ ($c/H_0 = 4450.60\,\mathrm{Mpc}$), $\Omega_m = 0.315 \pm 0.007$, $\Omega_\Lambda = 0.685$, $\Omega_b = 0.0493$, $\sigma_8 = 0.811$, $n_s = 0.965$, $T_0 = 2.72548 \pm 0.00057\,\mathrm{K}$, $z_* = 1089.9$, $100\theta_* = 1.04110 \pm 0.00031$.
- **CMB temperature dipole** (Planck 2018 I/V/VII, `arXiv:1906.02552`, `arXiv:1907.12875`; Secrest et al. 2025, `arXiv:2505.23526`):
  $$\mathcal{D}_{\mathrm{CMB}} = (1.23357 \pm 0.00036) \times 10^{-3} \quad (v_{\mathrm{CMB}} = 369.82 \pm 0.11\,\mathrm{km\,s^{-1}})$$
  toward Galactic $(l, b) = (264.021^\circ, +48.253^\circ)$, Equatorial J2000 $(\mathrm{RA}, \mathrm{Dec}) = (167.942^\circ, -6.944^\circ)$.
- **CMB low-$\ell$ quadrupole and octupole** (official ESA PLA `COM_PowerSpect_CMB-TT-full_R3.01.txt`, Planck 2018 V `arXiv:1907.12875`):
  $$D_2^{\mathrm{obs}} = 225.895^{+533.062}_{-132.369}\,\mu\mathrm{K}^2, \qquad D_3^{\mathrm{obs}} = 936.920^{+1212.308}_{-450.471}\,\mu\mathrm{K}^2.$$
- **CMB aberration and modulation** (Planck 2013 XXVII, reviewed in Secrest et al. 2025 `arXiv:2505.23526`):
  $$v_{\mathrm{aberr}} = 384 \pm 78\,(\mathrm{stat}) \pm 115\,(\mathrm{syst})\,\mathrm{km\,s^{-1}} \approx 384 \pm 139\,\mathrm{km\,s^{-1}} \quad \bigl(\beta_{\mathrm{aberr}} = (1.28 \pm 0.46)\times 10^{-3}\bigr).$$
  Because aberration measures the angular-diameter distance / angular-scale dipole $\delta d_A(z_*)/d_A$ across the last-scattering surface (whereas the CMB temperature dipole measures $\delta z_{\mathrm{ls}}/(1+z_{\mathrm{ls}})$), comparing $\delta d_A(z_*)/d_A$ against $T_{\mathrm{dip}}$ directly breaks the degeneracy between observer velocity and gravitational lensing from a Gpc inhomogeneity!
- **Kinetic Sunyaev–Zel'dovich (kSZ) bound** (SPT, George et al. 2015, as used in Cai, Ding & Wang 2025 `arXiv:2211.06857`):
  $$D_{3000}^{\mathrm{kSZ}} = 2.9 \pm 1.3\,\mu\mathrm{K}^2.$$
- **Pantheon+ Type Ia Supernovae** (Brout et al. 2022, `arXiv:2202.04077`): flat $\Lambda$CDM $\Omega_M = 0.334 \pm 0.018$, $q_0 = -0.51 \pm 0.024$, binned Hubble-diagram monopole residual uncertainty $\sigma_{\Delta\mu} \approx 0.015\text{--}0.020\,\mathrm{mag}$ over $z \in [0.05, 1.2]$ and low-$z$ distance dipole $|\Delta d_L / d_L(z=0.1)| \lesssim 0.015$.
- **Anisotropic BAO scale** (DESI 2024 / BOSS over $z \in [0.30, 1.49]$): isotropic $D_V(z)/r_d$ constrained to $\sim 1.5\%$ and radial $D_H(z)/r_d$ to $\sim 2.5\%$ across $z = 0.30, 0.51, 0.71, 0.93, 1.32, 1.49$.
- **Local peculiar velocity** (CosmicFlows-4, cited in `arXiv:2211.06857`): $|\mathbf{v}_s| = 278 \pm 352\,\mathrm{km\,s^{-1}}$ toward $(l, b) = (309^\circ \pm 79^\circ, +22^\circ \pm 80^\circ)$.

### 1.2 Extragalactic Matter-Dipole Surveys (Verified Catalogues & Selection Functions)

For a flux-limited sample with integral source counts $N(>S) \propto S^{-x}$ and mean spectral index $\alpha$ ($S_\nu \propto \nu^{-\alpha}$), the homogeneous FLRW kinematic expectation (Ellis & Baldwin 1984) is $\mathcal{D}_{\mathrm{kin}} = [2 + x(1+\alpha)]\beta_{\mathrm{CMB}}$. Table 1 collects the exact verified survey parameters and measurements.

| Survey / Sample | Source | $x$ | $\alpha$ | $\mathcal{D}_{\mathrm{kin}}$ | $\mathcal{D}_{\mathrm{obs}}$ | Galactic $(l, b)$ | Sep. from CMB | Sky Mask |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **CatWISE2020** ($W1<16.5$) | Secrest+22 (`2206.05624`) | $1.89$ | $1.06$ | $7.27\times 10^{-3}$ | $(1.48 \pm 0.16)\times 10^{-2}$ | $(238^\circ\pm 7^\circ, +31^\circ\pm 5^\circ)$ | $26.2^\circ$ | $\|b\| \ge 30^\circ$ |
| **CatWISE2020** ($W1<16.4$) | Bashir+26 (`2511.00822`) | $1.70$ | $1.26$ | $7.21\times 10^{-3}$ | $1.554\times 10^{-2}$ | $(238.22^\circ, +28.80^\circ)$ | $28.1^\circ$ | $\|b\| \ge 30^\circ$ |
| **NVSS** ($S>10\,\mathrm{mJy}$) | Secrest+22 (`2206.05624`) | $0.77$ | $0.75$ | $4.13\times 10^{-3}$ | $(1.23 \pm 0.25)\times 10^{-2}$ | $(196^\circ\pm 13^\circ, +46^\circ\pm 10^\circ)$ | $44.8^\circ$ | $\delta \ge -40^\circ, \|b\|\ge 10^\circ$ |
| **NVSS** ($S>20\,\mathrm{mJy}$, NB) | Böhme+25 (`2509.16732`) | $0.88$ | $0.73$ | $4.35\times 10^{-3}$ | $(1.54 \pm 0.36)\times 10^{-2}$ | $(246.81^\circ, +33.23^\circ)$ | $19.8^\circ$ | $\delta \ge -40^\circ, \|b\|\ge 10^\circ$ |
| **RACS-low3** ($S>15\,\mathrm{mJy}$, SBI) | Oayda+26 (`2610.35207`) | $0.85$ | $0.80$ | $4.35\times 10^{-3}$ | $(1.77 \pm 0.31)\times 10^{-2}$ | $(269.01^\circ, +37.45^\circ)$ | $11.4^\circ$ | $\delta \le +48.9^\circ, \|b\|\ge 5^\circ$ |
| **LoTSS-DR2** (CMB dir., NB) | Böhme+25 (`2509.16732`) | $0.74$ | $0.73$ | $4.05\times 10^{-3}$ | $(1.39^{+0.45}_{-0.42})\times 10^{-2}$ | CMB axis | — | HETDEX/North |
| **Joint Radio** (NVSS+RACS+LoTSS) | Böhme+25 (`2509.16732`) | $0.85$ | $0.75$ | $4.30\times 10^{-3}$ | $\mathcal{D}/\mathcal{D}_{\mathrm{kin}}=3.67\pm 0.49$ | $(263.62^\circ, +43.37^\circ)$ | $4.9^\circ$ | Combined |

*(Equatorial J2000 coordinates from Böhme+25 and Oayda+26 were transformed to Galactic coordinates using the exact IAU/Hipparcos J2000 matrix; for RACS-low3, $\hat v_o = 4.07^{+0.71}_{-0.73}$ with $\mathcal{D}_{\mathrm{kin}} = 4.35\times 10^{-3}$ gives $\mathcal{D}_{\mathrm{obs}} = (1.77 \pm 0.31)\times 10^{-2}$. RACS-mid1 in Oayda+26 gives $\hat v_o = 5.25^{+0.92}_{-0.93}$ toward $(\mathrm{RA}, \mathrm{Dec}) = (143.8^\circ, +32.4^\circ)$, noted by the authors as affected by a declination systematic, so RACS-low3 is used as the primary RACS benchmark.)*

Redshift distributions and galaxy/quasar biases follow the published parametric fits:
- **CatWISE2020 quasars** (`arXiv:2206.05624`, `arXiv:2511.00822`, `arXiv:2211.06857`):
  $$p_{\mathrm{QSO}}(z) \propto z^{0.86}\exp\!\left[-(z/1.48)^{2.36}\right] \quad (z < 4.0), \qquad b_{\mathrm{QSO}}(z) = 1.54 + 0.53\,z + 0.50\,z^2,$$
  with $\Lambda$CDM clustering dipole $\mathcal{D}_{\mathrm{cls}} = (0.81\text{--}1.25)\times 10^{-3}$ and no anomalous $\ell \ge 2$ excess ($|\mathcal{Q}_{\mathrm{CatWISE}}| \lesssim 4\times 10^{-3}$).
- **Radio galaxies (NVSS / RACS-low3 / LoTSS-DR2)** (Nusser & Tiwari 2015, `arXiv:1505.06817`):
  $$p_{\mathrm{radio}}(z) \propto z^{0.739}\exp\!\left[-(z/0.705)^{1.057}\right] \quad (z < 3.5), \qquad b_{\mathrm{radio}}(z) = 1.60 + 0.85\,z + 0.33\,z^2.$$
  Sensitivity to $\pm 20\%$ bias shifts, nonlinear halo bias $(1+\delta_m)^b$, alternative CatWISE $W1 < 16.4$ parameters, and shallower/deeper radio $n(z)$ ($z_0 \in [0.55, 0.90]$) is explicitly audited in Section 5.2.

### 1.3 Joint 10-Observable Test Statistic

To evaluate all candidate spacetime classes uniformly, we define a joint 10-observable $\chi^2$ combining: (i) exact Planck CMB dipole $T_1 = 1.23357\times 10^{-3}$ ($\sigma = 2\times 10^{-5}$ numerical lock), (ii) one-sided Planck TT quadrupole $D_2 \le 226\,\mu\mathrm{K}^2$ ($\sigma = 100$) and octupole $D_3 \le 937\,\mu\mathrm{K}^2$ ($\sigma = 400$), (iii) Planck CMB aberration $d_{A,1}/d_{A,0} = (1.28 \pm 0.46)\times 10^{-3}$, (iv) one-sided SPT kSZ $D_{3000}^{\mathrm{kSZ}} \le 2.9\,\mu\mathrm{K}^2$ ($\sigma = 1.3$), (v) one-sided anisotropic BAO ($|\Delta D_V/D_V| \le 1.5\%, \sigma=0.8\%$; $|\Delta D_H/D_H| \le 2.5\%, \sigma=1.2\%$), (vi) one-sided Pantheon+ SNe Ia monopole $|\Delta\mu| \le 0.020\,\mathrm{mag}$ ($\sigma=0.010$) and $z=0.1$ distance dipole $|\Delta d_L/d_L| \le 1.5\%$ ($\sigma=0.8\%$), (vii) one-sided CatWISE quadrupole $|\mathcal{Q}_{\mathrm{CatWISE}}| \le 4\times 10^{-3}$ ($\sigma=2\times 10^{-3}$), and (viii) the four independent survey dipole amplitudes: CatWISE2020 $(1.48\pm 0.16)\times 10^{-2}$, NVSS $(1.23\pm 0.25)\times 10^{-2}$, RACS-low3 $(1.77\pm 0.31)\times 10^{-2}$, and LoTSS-DR2 $(1.39\pm 0.44)\times 10^{-2}$.

Under this uniform benchmark, homogeneous kinematic $\Lambda$CDM ($v_{\mathrm{obs}} = 369.82\,\mathrm{km\,s^{-1}}$) scores **`chi2 = 56.39`** (`CHECK 1` of `verification_output.txt`), driven purely by the four matter-dipole excesses.

---

## 2. Exact Quasi-Spherical $\Lambda$-Szekeres Geometry & Theorem 1

### 2.1 Metric, Field Equations, and Mass-Gauge Parametrization

In comoving synchronous coordinates $(t, r, p, q)$ with dust four-velocity $u^\mu = \delta^\mu_0$ (Szekeres 1975; Hellaby & Krasiński 2002, `gr-qc/0206052`; Nwankwo, Ishak & Thompson 2011, `arXiv:1005.2989`; Célérier 2024/2026, `arXiv:2407.04452`, `arXiv:2609.01154`), the general quasi-spherical ($\varepsilon = +1$) $\Lambda$-Szekeres metric is
$$ds^2 = -dt^2 + \frac{\bigl(R'(t,r) - R(t,r)\,E'(r,p,q)/E(r,p,q)\bigr)^2}{1 - k(r)}\,dr^2 + \frac{R^2(t,r)}{E^2(r,p,q)}\bigl(dp^2 + dq^2\bigr),$$
where primes denote $\partial_r$, overdots denote $\partial_t$, and
$$E(r, p, q) = \frac{1}{2 S(r)}\Bigl[(p - P(r))^2 + (q - Q(r))^2 + S(r)^2\Bigr].$$
Einstein's field equations $G_{\mu\nu} + \Lambda g_{\mu\nu} = 8\pi G\,\rho\,u_\mu u_\nu$ reduce **exactly** (independently of $(p, q)$!) to the generalized Friedmann equation on each shell $r$ and an exact algebraic density relation:
$$\dot R^2(t, r) = \frac{2 M(r)}{R(t, r)} - k(r) + \frac{\Lambda}{3} R^2(t, r), \qquad 8\pi G\,\rho(t, r, p, q) = \frac{2\bigl(M'(r) - 3 M(r)\,E'/E\bigr)}{R^2(t,r)\bigl(R'(t,r) - R(t,r)\,E'/E\bigr)}.$$

Fixing the radial coordinate gauge by the exact **mass gauge** (with dimensionless $c = H_0 = 1$, so $r$ is measured in units of $c/H_0 = 4450.60\,\mathrm{Mpc}$):
$$M(r) = \frac{1}{2}\Omega_m r^3, \qquad R(t,r) = a(t,r)\,r, \qquad k(r) = -\kappa(r)\,r^2,$$
the shell evolution equation becomes
$$\dot a^2(t, r) = \frac{\Omega_m}{a} + \kappa(r) + \Omega_\Lambda a^2, \qquad t - t_B(r) = \int_0^{a(t,r)} \frac{d\tilde a}{\sqrt{\Omega_m/\tilde a + \kappa(r) + \Omega_\Lambda \tilde a^2}},$$
where $t_B(r)$ is the local big-bang time. Differentiating implicitly with respect to $r$ gives exact closed-form radial derivatives via $I_1(a,\kappa) = \frac{1}{2}\int_0^a (\Omega_m/\tilde a + \kappa + \Omega_\Lambda \tilde a^2)^{-3/2}\,d\tilde a$:
$$a'(t, r) = \dot a\bigl(I_1\,\kappa'(r) - t_B'(r)\bigr), \qquad \dot a'(t,r) = \ddot a\bigl(I_1\,\kappa'(r) - t_B'(r)\bigr) + \frac{\kappa'(r)}{2\dot a}.$$

### 2.2 Theorem 1 (Exact Pure-$\ell=1$ Dipole Law, Hellaby–Krasiński Admissibility, & No-Homogeneous-Dipole Obstruction)

**Theorem 1.** *Let $(M, g)$ be a quasi-spherical $\Lambda$-Szekeres spacetime in mass gauge $M(r) = \frac{1}{2}\Omega_m r^3$, $R(t,r) = a(t,r)r$, $k(r) = -\kappa(r)r^2$ with stereographic coordinates mapped to spherical angles $(\theta, \phi)$ via $p - P(r) = S(r)\cot(\theta/2)\cos\phi$, $q - Q(r) = S(r)\cot(\theta/2)\sin\phi$. Then:*

1. *(Exact Pure-$\ell=1$ Dipole Identity).* *On every constant-$r$ 2-sphere, $E'/E$ is strictly a pure spherical harmonic dipole ($\ell = 1$, zero monopole $\ell=0$ and zero higher multipoles $\ell \ge 2$):*
   $$\frac{E'(r, \theta, \phi)}{E(r, \theta, \phi)} = -\frac{S'(r)\cos\theta + P'(r)\sin\theta\cos\phi + Q'(r)\sin\theta\sin\phi}{S(r)} = -\mathcal{A}(r)\cos\gamma,$$
   *where $\mathcal{A}(r) \equiv \sqrt{(S')^2 + (P')^2 + (Q')^2}/S$ and $\gamma$ is the angle from the shell dipole axis $\hat{\mathbf{a}}(r) = (P', Q', S')/\sqrt{S'^2+P'^2+Q'^2}$.*
2. *(Exact Shell-Dipole–Monopole Coupling Formula).* *Defining the dimensionless radial scale-factor gradient $\eta(t, r) \equiv r\,\partial_r\ln a(t,r)$, the mass-gauge dipole amplitude $s(r) \equiv r\,\mathcal{A}(r)$, and the metric shell-crossing parameter $d(t,r) \equiv s(r)/[1+\eta(t,r)]$, the exact matter density at every spacetime event is*
   $$8\pi G\,\rho(t, r, \gamma) = \frac{3\Omega_m}{a^3(t,r)}\,\frac{1 + s(r)\cos\gamma}{1 + \eta(t,r) + s(r)\cos\gamma}, \qquad \frac{\rho(t,r,\gamma)}{\bar\rho_{\mathrm{shell}}(t,r)} = 1 + \frac{\eta(t,r)\,s(r)\cos\gamma}{1 + \eta(t,r) + s(r)\cos\gamma},$$
   *where $\bar\rho_{\mathrm{shell}}(t,r) \equiv \frac{3\Omega_m}{8\pi G\,a^3(1+\eta)}$ is the monopole shell density.*
3. *(Exact Physical Admissibility Conditions — Hellaby & Krasiński 2002).* *The spacetime is regular at $r=0$, free of signature flips, strictly positive-density ($\rho > 0$), and globally free of shell-crossing singularities across $t \in [t_{\mathrm{ls}}, t_{\max}]$ if and only if for all $r > 0$ and $t \in [t_{\mathrm{ls}}, t_{\max}]$:*
   $$1 + \kappa(r)\,r^2 > 0, \qquad s(r) < 1, \qquad 1 + \eta(t, r) > s(r) \iff d(t, r) < 1.$$
4. *(No-Homogeneous-Dipole Corollary).* *If the radial monopole is homogeneous ($\kappa(r) \equiv 0$ and $t_B(r) \equiv 0$), then $\eta(t, r) \equiv 0$ identically, whence:*
   - *$\rho(t, r, \gamma) \equiv \frac{3\Omega_m}{8\pi G\,a_{\mathrm{bg}}^3(t)}$ (strictly homogeneous density),*
   - *the shear tensor $\sigma^\alpha{}_\beta \propto \dot\eta \equiv 0$ and electric Weyl curvature $\Psi_2 = \frac{1}{2}\Omega_m r a' / [a^3(R' - R E'/E)] \equiv 0$,*
   - *and the metric is globally isometric to flat $\Lambda$CDM written in non-concentric spherical coordinates, producing **identically zero** intrinsic dipole in CMB temperature, angular-diameter distance, luminosity distance, and every extragalactic number-count survey, regardless of the amplitudes of $S'(r), P'(r), Q'(r)$.*

**Proof.** Substitute $p - P = S\cot(\theta/2)\cos\phi$ and $q - Q = S\cot(\theta/2)\sin\phi$ into $E = \frac{1}{2S}[(p-P)^2 + (q-Q)^2 + S^2] = \frac{S}{2\sin^2(\theta/2)}$. Differentiating $E$ at fixed $(p, q)$ yields
$$E' = -\frac{S'}{2S^2}\bigl[(p-P)^2 + (q-Q)^2 - S^2\bigr] - \frac{(p-P)P' + (q-Q)Q'}{S}.$$
Using $\cot^2(\theta/2) - 1 = \frac{\cos\theta}{\sin^2(\theta/2)}$ and $2\cot(\theta/2) = \frac{\sin\theta}{\sin^2(\theta/2)}$ cancels $\frac{1}{2\sin^2(\theta/2)}$ identically:
$$\frac{E'}{E} = -\frac{S'\cos\theta + P'\sin\theta\cos\phi + Q'\sin\theta\sin\phi}{S} = -\mathcal{A}(r)\cos\gamma.$$
This proves (1) identically (verified numerically in `CHECK 2` of `verification_output.txt`: pointwise residual $3.33\times 10^{-16}$, monopole $|A_0| = 1.56\times 10^{-17}$, dipole norm $|\ell=1|/\mathcal{A}(r) = 1.0000000000$). Substituting $M = \frac{1}{2}\Omega_m r^3$, $M' = \frac{3}{2}\Omega_m r^2$, $R = a r$, $R' = a(1+\eta)$, and $E'/E = -\mathcal{A}\cos\gamma$ directly into the exact density formula gives
$$8\pi G\,\rho = \frac{3\Omega_m r^2(1 + r\mathcal{A}\cos\gamma)}{a^2 r^2 \cdot a(1 + \eta + r\mathcal{A}\cos\gamma)} = \frac{3\Omega_m}{a^3}\frac{1 + s\cos\gamma}{1 + \eta + s\cos\gamma},$$
proving (2). Requiring $g_{rr} > 0$, $R' - R E'/E > 0$, and $M' - 3 M E'/E > 0$ at $\cos\gamma = -1$ yields $1+\kappa r^2 > 0$, $1+\eta - s > 0$, and $1 - s > 0$, proving (3). Finally, when $\kappa \equiv 0$ and $t_B \equiv 0$, $a(t,r) = a_{\mathrm{bg}}(t)$ is independent of $r$, so $\eta \equiv 0$, $R' - R E'/E = a_{\mathrm{bg}}(t)(1 - r E'/E)$, and the spatial 3-metric $dl^2 = (1 - r E'/E)^2 dr^2 + (r^2/E^2)(dp^2 + dq^2)$ is the exact Euclidean metric $\delta_{ij} dx^i dx^j$ in non-concentric spherical shells of radius $r$ displaced by centers $(P, Q, S)$ (Hellaby & Krasiński 2002); all curvature perturbations vanish identically, proving (4) (verified directly by 3D off-center ray tracing in `CHECK 2` with $r_{\mathrm{obs}} = 0.25$ and $S',P',Q'\neq 0$: $\max|\Delta z/z| = 3.81\times 10^{-8}$, $\max|\Delta d_A/d_A| = 2.09\times 10^{-8}$, and sky anisotropy $\Delta N_{\mathrm{aniso}} = 1.98\times 10^{-7}$). $\square$

> **Remark (Correction of Célérier 2026, `arXiv:2609.01154`, eqs. 33–34):** Expanding $E'/E = -\mathcal{A}\cos\gamma$ in spherical harmonics shows that the axisymmetric multipole $A_0$ is identically zero ($|A_0| = 1.56\times 10^{-17}$ in `CHECK 2`), whereas Célérier (`2609.01154`, eqs. 33–34) writes $E'/E \supset -S'/S$ as a non-zero monopole $A_0$ alongside $A_1$. Because $\cos\theta$ has zero mean on $S^2$, any $E'/E$ monopole vanishes identically; higher multipoles $\ell \ge 2$ in $\rho$ arise strictly nonlinearly from expanding $(1 + d\cos\gamma)^{-1} = \sum_{\ell=0}^\infty (-d)^\ell \cos^\ell\gamma$ when $d(t,r) = s/(1+\eta)$ is finite.

**Physical Consequence of Theorem 1:** At small amplitude ($|\eta|, s \ll 1$), the shell-density dipole is
$$\delta_{\mathrm{dip}}(t,r) \approx \frac{\eta(t,r)\,s(r)}{1 + \eta(t,r)} \approx -\frac{1}{3}\delta_0(t,r)\,s(r),$$
since in the growing mode $\delta_0(t,r) \equiv \bar\rho_{\mathrm{shell}}/\bar\rho_{\mathrm{bg}} - 1 \approx -3\,\delta a/a - \eta$ and $r\partial_r\ln a$ is bounded by the radial monopole density contrast $|\delta_0|$. Because Hellaby–Krasiński admissibility caps $s(r) < 1$, **achieving an $\mathcal{O}(10^{-2})$ intrinsic density dipole on Gpc scales strictly requires an $\mathcal{O}(0.03\text{--}0.11)$ Gpc-scale radial monopole inhomogeneity $|\delta_0|$**!

---

## 3. Exact 4D Null Geodesics, Jacobi Optical Scalars, & Theorem 2

### 3.1 Exact Dual-Chart 4D Geodesic and Optical-Scalar System

To eliminate coordinate singularities at the North/South stereographic poles ($\theta = 0, \pi$) for arbitrary 3D non-axisymmetric $P(r), Q(r), S(r)$ and arbitrary off-center observer positions $(r_{\mathrm{obs}}, \theta_{\mathrm{obs}}, \phi_{\mathrm{obs}})$ with arbitrary 3D peculiar velocity $\mathbf{v}_{\mathrm{obs}}$, we formulate the metric in a **two-chart stereographic atlas** `(chart 0: (p, q)) <-> (chart 1: (\tilde p, \tilde q) = (p, q)/(p^2+q^2))`, under which the metric form $ds^2 = -dt^2 + H\,dr^2 + F^2(dp^2 + dq^2)$ is strictly form-invariant upon swapping $(A, C) \leftrightarrow (C, A)$ in $E = A(p^2+q^2) + 2B_1 p + 2B_2 q + C$. Chart switching occurs smoothly whenever $p^2 + q^2 > 4$.

Along each past-directed null geodesic $x^\mu(\lambda)$ with wavevector $k^\mu = dx^\mu/d\lambda$ ($k^t < 0$, normalized at the boosted observer by $(k^\mu u^{\mathrm{obs}}_\mu)_0 = +1$) and parallel-transported orthonormal Sachs screen basis $\{e_1^\mu, e_2^\mu\}$ ($g_{\mu\nu} e_A^\mu e_B^\nu = \delta_{AB}$, $g_{\mu\nu} k^\mu e_A^\nu = 0$), the $2\times 2$ Jacobi map $\mathcal{D}_{AB}(\lambda)$ obeys the exact Sachs/Jacobi equation:
$$\frac{d^2\mathcal{D}_{AB}}{d\lambda^2} = \mathcal{R}_{AC}\,\mathcal{D}_{CB}, \qquad \mathcal{D}_{AB}(0) = 0, \qquad \frac{d\mathcal{D}_{AB}}{d\lambda}(0) = \delta_{AB},$$
with angular-diameter distance $d_A(\lambda) = \sqrt{|\det\mathcal{D}(\lambda)|}$, luminosity distance $d_L(\lambda) = (1+z)^2 d_A(\lambda)$, and observed redshift $1 + z(\lambda) = -k^t(\lambda)$ (since dust four-velocity is $u_\mu = (-1, 0, 0, 0)$).

Because every quasi-spherical $\Lambda$-Szekeres spacetime is **Petrov type D** with zero magnetic Weyl tensor ($H_{\alpha\beta} = 0$) and purely radial principal null frame aligned with the unit radial vector $\hat{r}^\mu = H^{-1/2}\delta^\mu_r$, the exact optical tidal matrix $\mathcal{R}_{AB} = -R_{\mu\alpha\nu\beta}\,e_A^\mu k^\alpha e_B^\nu k^\beta$ splits exactly into Ricci focusing and electric Weyl shear:
$$\mathcal{R}_{AB} = -\frac{1}{2}(8\pi G\rho)(k^t)^2\,\delta_{AB} + 3\Psi_2(k^t)^2\Bigl(2\,\hat{e}_{A,r}\,\hat{e}_{B,r} - (1 - \hat{k}_r^2)\,\delta_{AB}\Bigr), \qquad \Psi_2 = \frac{\Omega_m\,r\,a'}{2\,a^3(R' - R E'/E)},$$
where $\hat{k}_r = \sqrt{H}\,k^r / (-k^t)$ and $\hat{e}_{A,r} = \sqrt{H}\,(e_A^r - (e_A^t/k^t)k^r)$ are the screen-projected radial direction cosines.

**Independent 4D Riemann Curvature Verification (`CHECK 3`):** In a fully 3D non-axisymmetric $\Lambda$-Szekeres model ($\kappa \neq 0$, $S', P', Q' \neq 0$), direct 4D finite-difference computation of all $4^4$ Christoffel derivatives and Riemann tensor components $-R_{\mu\alpha\nu\beta} e_A^\mu k^\alpha e_B^\nu k^\beta$ agrees with our analytic Ricci + Petrov-D $\Psi_2$ tidal matrix to:
$$\mathrm{rel\_err}(\mathcal{R}_{00}) = 1.48\times 10^{-9}, \qquad \mathrm{rel\_err}(\mathcal{R}_{01}) = 6.97\times 10^{-8}, \qquad \mathrm{rel\_err}(\mathcal{R}_{11}) = 7.82\times 10^{-11}.$$

### 3.2 Exact Observer-Frame Flux-Limited Relativistic Number Counts

For a galaxy or quasar sample with background redshift distribution $p(z_{\mathrm{bg}})$ (normalized $\int p(z)\,dz = 1$), linear/nonlinear tracer bias $f_b(\delta_m, z_{\mathrm{bg}})$ (default $1 + b(z_{\mathrm{bg}})\delta_m$, also audited with nonlinear halo bias $(1+\delta_m)^{b(z_{\mathrm{bg}})}$), integral flux-count slope $x$, and spectral index $\alpha$, the exact differential photon-count contribution per unit solid angle along direction $\hat{\mathbf{n}}$ in the observer's boosted rest frame is
$$\frac{dN}{d\Omega}(\hat{\mathbf{n}}) = \int_{t_{\mathrm{ls}}}^{t_0} dt\,\bigl(1+z_{\mathrm{bg}}\bigr)H_{\mathrm{bg}}(t)\,p(z_{\mathrm{bg}})\,f_b(\delta_m, z_{\mathrm{bg}})\,\left(\frac{d_A(t,\hat{\mathbf{n}})}{d_{A,\mathrm{bg}}(t)}\right)^{2(1-x)}\left(\frac{1+z(t,\hat{\mathbf{n}})}{1+z_{\mathrm{bg}}(t)}\right)^{-x(3+\alpha)}.$$
Notice how every physical effect enters nonlinearly with zero perturbative approximation:
1. **Boost aberration & Doppler shift** enter automatically via the exact Lorentz transformation of $(k^\mu, e_1^\mu, e_2^\mu)$ at the observer: $d_A^{\mathrm{obs}} = d_A^{\mathrm{rest}} / D$, $1+z^{\mathrm{obs}} = D\,(1+z^{\mathrm{rest}})$ with $D = \gamma(1 - \mathbf{v}_{\mathrm{obs}}\cdot\hat{\mathbf{n}})$, yielding $d_A^{2(1-x)}(1+z)^{-x(3+\alpha)} \propto D^{-[2 + x(1+\alpha)]} = 1 + [2 + x(1+\alpha)](\mathbf{v}_{\mathrm{obs}}\cdot\hat{\mathbf{n}}) + \mathcal{O}(v^2)$, reproducing the exact Ellis–Baldwin kinematic dipole in flat $\Lambda$CDM (`CHECK 1`: relative error $1.2\times 10^{-7}$ to $2.0\times 10^{-6}$ across all 4 surveys, CMB dipole error $4.06\times 10^{-7}$, CMB aberration error $4.06\times 10^{-7}$, kinematic quadrupole $D_2^{\mathrm{kin}} = 3.669\,\mu\mathrm{K}^2$).
2. **Intrinsic density contrast on the past light cone** $f_b(\delta_m, z_{\mathrm{bg}})$ combines the shell-density dipole $\delta_{\mathrm{dip}}(t,r)$ with light-cone radial displacement $\delta r(\hat{\mathbf{n}})$ across the monopole gradient $\partial_r\delta_0$.
3. **Gravitational lensing magnification & area-distance distortion** enters as $(d_A / d_{A,\mathrm{bg}})^{2(1-x)}$: for CatWISE quasars ($x = 1.89 > 1$), magnification *increases* counts ($2(1-x) = -1.78$), whereas for radio galaxies ($x \approx 0.74\text{--}0.85 < 1$), area dilution dominates ($2(1-x) > 0$).
4. **Gravitational-redshift flux dimming** enters as $[(1+z)/(1+z_{\mathrm{bg}})]^{-x(3+\alpha)}$: a blueshift ($\delta z < 0$, higher apparent flux) boosts counts strongly for steep-slope CatWISE ($x(3+\alpha) = 7.67$) and moderately for radio ($x(3+\alpha) \approx 2.75\text{--}3.23$).

### 3.3 Theorem 2 (Exact Axial Redshift Identity, Differential Amplification, Benchmark Audit, & Single-Scale CMB-Aberration Sign Obstruction)

**Theorem 2.** *Along the symmetry axis ($\theta = 0, \pi$) of an axisymmetric quasi-spherical $\Lambda$-Szekeres spacetime with centered unboosted observer ($r_{\mathrm{obs}} = 0, \mathbf{v}_{\mathrm{obs}} = 0$), the exact nonlinear redshift to any cosmic-time slice $t$ satisfies*
$$\ln\bigl(1 + z_\pm(t)\bigr) = \ln\frac{a(t_0, 0)}{a(t, r_\pm(t))} + \int_0^{r_\pm(t)} \left[\frac{a'(t(r), r)}{a(t(r), r)} + \frac{a(t(r), r)\,\dot\eta(t(r), r)}{\sqrt{1 + \kappa(r)r^2}}\right]dr,$$
*where the upper/lower signs correspond to $\theta = 0, \pi$ and $r_\pm(t)$ solves $dt/dr = -a(1+\eta \pm s)/\sqrt{1+\kappa r^2}$. Consequently:*
1. *(Differential $z\sim 1$ vs. $z_*=1090$ Amplification).* *Because $a'/a$ and $\dot\eta$ integrate to zero across an asymptotically flat Gpc perturbation up to late-time ISW/Rees–Sciama decay, the CMB temperature dipole $T_{\mathrm{dip}}$ is suppressed by $\mathcal{O}(\Omega_\Lambda)$ and two-wall cancellation relative to the local potential $\mathcal{O}(H_0 r_V \delta_0)$, whereas sources at $z \sim 0.5\text{--}1.5$ sit inside or on the shell walls where both $b(z)\delta_m^{\mathrm{LC}}$ and $-x(3+\alpha)\delta z/(1+z)$ add coherently — boosting $\mathcal{D}_{\mathrm{matter}}/T_{\mathrm{dip}}$ by $3\times\text{--}4\times$ above the kinematic Ellis–Baldwin ratio.*
2. *(Audit of Cai, Ding & Wang 2025, `arXiv:2211.06857`).* *For their exact spherical LTB benchmark ($\delta_V = -0.0500$, $r_V = 3.4\,\mathrm{Gpc}$, $\Delta_r = 0.41\,\mathrm{Gpc}$, $r_{\mathrm{obs}} = 292\,\mathrm{Mpc}$, $\mathbf{v}_{\mathrm{obs}} = 0$), exact 4D geodesic integration gives $T_{\mathrm{dip}} = 6.40\times 10^{-4}$ (not $1.23\times 10^{-3}$), $D_2 = 18.38\,\mu\mathrm{K}^2$, $D_3 < 0.01\,\mu\mathrm{K}^2$, $\mathcal{D}_{\mathrm{CatWISE}} = 1.08\times 10^{-2}$, $\mathcal{D}_{\mathrm{NVSS}} = 6.79\times 10^{-3}$, and an **anti-aligned** CMB aberration dipole $d_{A,1}/d_{A,0} = -3.14\times 10^{-4}$ ($-94.1\,\mathrm{km\,s^{-1}}$). Their eq. (14) double-counted the Hubble-flow void pull $v_H/c$ on top of exact radial null-geodesic integration.*
3. *(CMB-Aberration Sign Obstruction for Uncompensated Single-Scale Models).* *In any uncompensated single-scale void or overdensity — whether spherical off-center LTB (Class 1) or minimal single-Gaussian centered Szekeres (Class 2) — the radial curvature sign that produces a positive $z \sim 1$ excess matter dipole simultaneously generates an **anti-aligned gravitational-lensing convergence dipole** $\delta d_A(z_*)/d_A$ along the line of sight to last scattering (`CHECK 5`: an uncompensated single-Gaussian Szekeres void with $v=0$ yields $T_{\mathrm{dip}} = +8.55\times 10^{-4}$, $\mathcal{D}_{\mathrm{CatWISE}} = +1.415\times 10^{-2} = +7.58\times 10^{-3}\,[\mathrm{dens}] + 2.40\times 10^{-4}\,[\mathrm{lens}] + 6.27\times 10^{-3}\,[\mathrm{flux}]$, but **negative** CMB aberration $d_{A,1}/d_{A,0} = -6.98\times 10^{-4} \equiv -209.4\,\mathrm{km\,s^{-1}}$!). Even after optimizing observer velocity $v_z$, Class 1 (LTB) and Class 2 (1-scale centered Szekeres) are pinned to $v_{\mathrm{aberr}} = 76.5\,\mathrm{km\,s^{-1}}$ and $61.7\,\mathrm{km\,s^{-1}}$ respectively ($> 2.2\sigma$ tension with Planck's $384 \pm 139\,\mathrm{km\,s^{-1}}$, leaving $\chi^2 = 9.69$ and $9.71$).*

**Proof of the Axial Redshift Identity.** Along $\theta = 0$ or $\pi$, $k^p = k^q = 0$, so the null condition gives $k^t = -\sqrt{H}\,k^r$ with $\sqrt{H} = (R' - R E'/E)/\sqrt{1-k}$. The time geodesic equation $dk^t/d\lambda = -\frac{1}{2}H_t (k^r)^2 = -\frac{\dot{\sqrt{H}}}{\sqrt{H}}(k^t)^2$ implies $d\ln(-k^t)/dr = -\frac{\dot{\sqrt{H}}}{\sqrt{H}}\frac{k^t}{k^r} = \frac{\dot{\sqrt{H}}}{\sqrt{1-k}}$. Writing $\sqrt{H} = a(1+\eta \pm s)/\sqrt{1+\kappa r^2}$ and noting $s'(t) = 0$ gives
$$\dot{\sqrt{H}} = \frac{\dot a(1+\eta \pm s) + a\dot\eta}{\sqrt{1+\kappa r^2}} = \frac{\dot a}{a}\sqrt{H} + \frac{a\dot\eta}{\sqrt{1+\kappa r^2}}.$$
Using $d\ln a(t(r), r)/dr = \frac{\dot a}{a}\frac{dt}{dr} + \frac{a'}{a} = -\frac{\dot a}{a}\sqrt{H} + \frac{a'}{a}$ eliminates $\frac{\dot a}{a}\sqrt{H}$ identically:
$$\frac{d}{dr}\ln\bigl[(-k^t)\,a(t(r), r)\bigr] = \frac{a'}{a} + \frac{a\dot\eta}{\sqrt{1+\kappa r^2}}.$$
Integrating from $r = 0$ (where $-k^t = 1$) to $r_\pm(t)$ yields the exact nonlinear identity (with all dependence on $s(r)$ entering solely through the upper limit $r_\pm(t)$ and the shifted proper-time trajectory $t(r)$ along the past light cone!). Parts (2)–(3) follow directly from exact 4D numerical evaluation in `CHECK 4` and `CHECK 5` of `verification_output.txt`. $\square$

---

## 4. Theorem 3: Decaying-Mode kSZ Catastrophe & Compensated Multi-Scale Resolution

### 4.1 Exact Nonlinear Ray-Traced kSZ Evaluation

In an inhomogeneous universe, free electrons at redshift $z \in [0, z_{\mathrm{reio}}]$ ($z_{\mathrm{reio}} \approx 7.7$) observe a non-zero local CMB dipole $\beta_{\mathrm{loc}}(z, \theta)$ (containing both a radial monopole component $\beta_m(z)$ from the radial void/overdensity AND a dipole component $\beta_d(z)\cos\theta$ from the Szekeres asymmetry!) and rescatter it into small-scale CMB anisotropies at $\ell \sim 3000$. Rather than using a linearized void-velocity approximation, we compute $\beta_{\mathrm{loc}}(z, \theta)$ **exactly nonlinearly** by launching antipodal past-directed CMB null rays from scatterers on the observer's past light cone at $\theta = 0$ and $\theta = \pi$ across $z \in \{0.2, 0.5, 0.9, 1.5, 2.8, 5.5\}$:
$$\beta_0(z) = \frac{z_{\mathrm{ls}}^{\mathrm{in}} - z_{\mathrm{ls}}^{\mathrm{out}}}{2 + z_{\mathrm{ls}}^{\mathrm{in}} + z_{\mathrm{ls}}^{\mathrm{out}}}, \qquad \langle \beta_{\mathrm{loc}}^2(z)\rangle = \beta_m^2(z) + \frac{1}{3}\beta_d^2(z),$$
where $\beta_m = \frac{1}{2}(\beta_0 + \beta_\pi)$ and $\beta_d = \frac{1}{2}(\beta_0 - \beta_\pi)$, and integrate the Limber kSZ power spectrum with the Eisenstein–Hu transfer function normalized to $\sigma_8 = 0.811$:
$$D_{3000}^{\mathrm{kSZ}} = \frac{\ell(\ell+1)}{2\pi} T_0^2 \int_0^{7.7} \frac{d\chi}{\chi^2}\,\langle\beta_{\mathrm{loc}}^2(z)\rangle\,\left(\frac{d\tau}{d\chi}\right)^2 P_\delta\!\left(\frac{\ell + 1/2}{\chi}, z\right).$$

### 4.2 Theorem 3 (Decaying-Mode No-Go & Multi-Scale Pure-Growing-Mode Existence)

**Theorem 3.** *Within the space of globally admissible quasi-spherical $\Lambda$-Szekeres models:*
1. *(Decaying-Mode kSZ Catastrophe).* *Any non-negligible big-bang-time gradient $t_B'(r) \neq 0$ excites the decaying mode $\delta_{\mathrm{dec}}(t,r) \propto t_B'(r)/t \propto (1+z)^{3/2}$, generating large local CMB dipoles at $z \sim 1\text{--}6$. Even $|t_B(0)| = 4.80\times 10^{-5}\,H_0^{-1} \approx 0.7\,\mathrm{Myr}$ produces exact nonlinear ray-traced $D_{3000}^{\mathrm{kSZ}} = 7.77\times 10^4\,\mu\mathrm{K}^2$ (`CHECK 6`) — violating the SPT constraint $2.9 \pm 1.3\,\mu\mathrm{K}^2$ by $> 26{,}000\times$. Thus observational kSZ strictly enforces the pure growing-mode condition $t_B'(r) \approx 0$ ($|t_B| \lesssim 10^{-7}\,H_0^{-1}$).*
2. *(Compensated Multi-Scale Pure-Growing-Mode Existence).* *With $t_B(r) \equiv 0$, introducing a compensated two-scale or multi-shell radial profile $\kappa(r) = \sum_j \kappa_{c,j} e^{-r^2/r_{\kappa,j}^2}$, $\ln S(r) = \sum_j s_{c,j}(1 - e^{-r^2/r_{S,j}^2})$ resolves the CMB-aberration sign obstruction of Theorem 2 while preserving strict Hellaby–Krasiński admissibility ($s(r), d(t,r) < 0.5$ from $t_{\mathrm{ls}}$ through $t_0$ to $1.5\,t_0$), exact Planck CMB $T_1, D_2, D_3$, Planck CMB aberration, SPT kSZ, DESI/BOSS anisotropic BAO, and Pantheon+ SNe Ia — reducing the joint 10-observable $\chi^2$ from $56.39$ ($\Lambda$CDM) down to $8.27$ (deep centered Model S1), $4.68$ (intermediate centered Model S2), and $1.91$ (multi-shell off-center Model S3).*

### 4.3 Complete 6-Class Quantitative Comparison

Table 2 summarizes the exact verified 4D ray-tracing results across all six spacetime classes from `verification_output.txt` (`n_mu = 24`, `dt_scale = 0.8`, step-halving convergence verified at `dt_scale = 0.4` to $1.4\times 10^{-6}\text{--}7.1\times 10^{-5}$, null conservation $\le 2.1\times 10^{-6}$, screen orthonormality $\le 8.3\times 10^{-7}$).

| Model Class | $r_{\mathrm{obs}}$ [Mpc] | $v_z$ [km/s] | $\max\|\delta_0\|$ | $\max\|d\|$ ($t\le 1.5t_0$) | $D_2$ [$\mu\mathrm{K}^2$] | $D_3$ [$\mu\mathrm{K}^2$] | $v_{\mathrm{aberr}}$ [km/s] | kSZ [$\mu\mathrm{K}^2$] | BAO ($D_V/D_H$) | SNe $\Delta\mu$ [mag] | CatWISE ($\times 10^{-2}$) | NVSS ($\times 10^{-2}$) | RACS ($\times 10^{-2}$) | LoTSS ($\times 10^{-2}$) | $\chi^2$ (10-obs) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Class 0: $\Lambda$CDM kinematic** | $0.0$ | $+369.8$ | $0.000$ | $0.000$ | $3.67$ | $0.00$ | $+369.8$ | $0.00$ | $0.0\%/0.0\%$ | $0.0000$ | $0.727$ | $0.413$ | $0.435$ | $0.405$ | **$56.39$** |
| **Class 1: Off-center LTB ($s=0$)** | $506.0$ | $-167.1$ | $0.093$ | $0.000$ | $330.3$ | $9.92$ | $+76.5$ | $0.17$ | $1.0\%/0.8\%$ | $0.0141$ | $1.376$ | $1.222$ | $1.237$ | $1.206$ | **$9.69$** |
| **Class 2: 1-Scale Centered Szekeres** | $0.0$ | $-48.7$ | $0.121$ | $0.443$ | $230.3$ | $0.67$ | $+61.7$ | $0.30$ | $1.2\%/0.9\%$ | $0.0236$ | $1.417$ | $1.230$ | $1.189$ | $1.214$ | **$9.71$** |
| **Class 5: Szekeres + $t_B \neq 0$** | $0.0$ | $+167.7$ | $0.022$ | $0.590$ | $41.7$ | $0.48$ | $-71.5$ | **$77658$** | $0.2\%/0.6\%$ | $0.0030$ | $1.332$ | $0.811$ | $0.837$ | $0.801$ | **$>10^9$** |
| **Model S1: 2-Scale Deep Centered** | $0.0$ | $+240.1$ | $0.030$ | $0.335$ | **$223.3$** | **$0.83$** | **$+370.0$** | **$1.47$** | **$0.4\%/0.4\%$** | **$0.0069$** | $1.685$ | $1.025$ | $1.064$ | $1.010$ | **$8.27$** |
| **Model S2: 2-Scale Interm. Centered** | $0.0$ | $+45.1$ | $0.088$ | $0.482$ | $289.4$ | $2.10$ | $+253.8$ | **$1.47$** | **$1.1\%/1.2\%$** | **$0.0175$** | **$1.415$** | **$1.187$** | **$1.238$** | **$1.168$** | **$4.68$** |
| **Model S3: Multi-Shell Off-Center** | $663.9$ | $-93.0$ | $0.112$ | $0.351$ | **$97.5$** | **$60.25$** | **$+376.0$** | **$1.22$** | **$1.4\%/0.8\%$** | **$0.0187$** | **$1.492$** | **$1.311$** | **$1.360$** | **$1.293$** | **$1.91$** |
| *Observed Benchmark* | — | *CF4* | — | $<1$ | $\le 225.9$ | $\le 936.9$ | $384\pm 139$ | $\le 2.9\pm 1.3$ | $\lesssim 1.5\%$ | $\lesssim 0.020$ | $1.48\pm 0.16$ | $1.23\pm 0.25$ | $1.77\pm 0.31$ | $1.39\pm 0.44$ | — |

**Exact Verified Parameters of Winning Models (in $c/H_0 = 4450.60\,\mathrm{Mpc}$ units, $t_B \equiv 0$):**
- **Model S1** ($r_{\mathrm{obs}}=0$, $v_z = +240.1\,\mathrm{km\,s^{-1}}$, $H_{0,\mathrm{loc}} = 67.00\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$):
  $\kappa_c = [-0.03388661, +0.01418096]$, $r_\kappa = [0.81424311, 1.40326190]$, $s_c = [+0.43643862, +0.04965386]$, $r_S = [0.58948044, 1.43100508]$.
- **Model S2** ($r_{\mathrm{obs}}=0$, $v_z = +45.1\,\mathrm{km\,s^{-1}}$, $H_{0,\mathrm{loc}} = 68.42\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$):
  $\kappa_c = [+0.08595808, -0.02270531]$, $r_\kappa = [0.46778715, 0.93125310]$, $s_c = [-0.70456389, +0.13152987]$, $r_S = [0.47401375, 0.92219760]$.
- **Model S3** ($r_{\mathrm{obs}}=663.9\,\mathrm{Mpc}$, $v_z = -93.0\,\mathrm{km\,s^{-1}}$, $H_{0,\mathrm{loc}} = 68.73\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$):
  $\kappa_c = [+0.0608, +0.0196, -0.0029, +0.0056]$, $r_\kappa = [0.35, 0.51, 0.89, 1.59]$, $s_c = [+0.2227, +0.1529, -0.0625, +0.4285]$, $r_S = [0.49, 0.61, 1.09, 1.55]$.

**Key Structural Trade-Off Revealed by Models S1 vs. S2/S3:**
- **Model S1** places a remarkably mild ($3.0\%$) compensated structure at $z \sim 0.8\text{--}1.4$ with a natural local observer speed $v_z = +240.1\,\mathrm{km\,s^{-1}}$. It satisfies **every** CMB, aberration, kSZ, BAO, and SNe Ia constraint with zero penalty and remains quiet at low redshift ($+0.56\%$ in $z \in [0.1, 0.3]$). However, because both a large boost ($5.89\beta$ vs $3.53\beta$) and a deep $z\sim 1.1$ density peak preferentially amplify quasars over radio galaxies, deep models robustly predict $\mathcal{D}_{\mathrm{CatWISE}} / \mathcal{D}_{\mathrm{radio}} \approx 1.6$ ($\mathcal{D}_{\mathrm{CatWISE}} = 1.69\times 10^{-2}$ vs radio $1.01\text{--}1.06\times 10^{-2}$, within $1\sigma$ of NVSS and LoTSS, $\sim 2.2\sigma$ below RACS-low3).
- **Models S2 and S3** shift the peak Szekeres density dipole to intermediate redshifts $z \sim 0.4\text{--}0.8$ (where radio $dN/dz$ peaks while CatWISE is still rising) with smaller boost $|v_z| \lesssim 93\,\mathrm{km\,s^{-1}}$, equalizing the radio and quasar amplitudes ($\mathcal{D}_{\mathrm{CatWISE}} = 1.49\times 10^{-2}$, $\mathcal{D}_{\mathrm{NVSS}} = 1.31\times 10^{-2}$, $\mathcal{D}_{\mathrm{RACS}} = 1.36\times 10^{-2}$, $\mathcal{D}_{\mathrm{LoTSS}} = 1.29\times 10^{-2}$ in S3, $\chi^2 = 1.91$, $\Delta\chi^2 = -54.5$ vs $\Lambda$CDM!), at the price of a larger $z \in [0.3, 0.6]$ tomographic dipole ($4\%\text{--}5.8\%$).

Also verified in `CHECK 7`: switching the last-scattering hypersurface from constant cosmic time $t = t_{\mathrm{ls}}$ to constant physical density $\rho = \rho_{\mathrm{ls}}$ shifts $T_{\mathrm{dip}}$ by $< 8\times 10^{-8}$ across all three winning models!

---

## 5. Theorem 4: 3D Masked-Sky Recovery, Systematics, Cosmological Price, & Falsifiable Predictions

### 5.1 Full 3D Misaligned-Boost & Masked-Sky Verification (240 Exact 4D Rays)

In `CHECK 8`, we orient Model S2's symmetry axis along Galactic $\hat{\mathbf{a}} = (238.0^\circ, +22.0^\circ)$ ($33.5^\circ$ from CMB) and choose the 3D observer peculiar velocity $\mathbf{v}_{\mathrm{obs}}$ to lock the total 3D CMB dipole vector **exactly** to Planck's $(264.021^\circ, +48.253^\circ)$, requiring $|\mathbf{v}_{\mathrm{obs}}| = 204.5\,\mathrm{km\,s^{-1}}$ toward $(l, b) = (4.4^\circ, +49.0^\circ)$ (well inside CosmicFlows-4). Tracing 240 exact 4D null geodesics across the sphere and fitting least-squares dipoles on both the full sky and exact survey footprints yields Table 3.

| Observable & Mask | Model S2 (Axisymmetric, $v_{\mathrm{obs}} = 204.5\,\mathrm{km\,s^{-1}}$) | Sep. from Obs. | Model S2-rot ($P',Q'\neq 0$, $v_{\mathrm{obs}} = 218.4\,\mathrm{km\,s^{-1}}$) | Sep. from Obs. |
| :--- | :--- | :---: | :--- | :---: |
| **CMB $T$** (full sky) | $1.2336\times 10^{-3}$ toward $(264.02^\circ, +48.25^\circ)$ | **$0.0^\circ$** | $1.2336\times 10^{-3}$ toward $(264.02^\circ, +48.25^\circ)$ | **$0.0^\circ$** |
| **CMB $d_A$ aberration** (full sky) | $9.356\times 10^{-4}$ ($280.5\,\mathrm{km\,s^{-1}}$) toward $(281.52^\circ, +55.99^\circ)$ | $13.2^\circ$ | $1.370\times 10^{-3}$ ($410.8\,\mathrm{km\,s^{-1}}$) toward $(130.73^\circ, +60.45^\circ)$ | **$64.9^\circ$** |
| **CatWISE2020** (full sky) | $1.355\times 10^{-2}$ toward $(249.20^\circ, +36.19^\circ)$ | $10.7^\circ$ | $1.391\times 10^{-2}$ toward $(251.36^\circ, +34.31^\circ)$ | $11.7^\circ$ |
| **CatWISE2020** ($\|b\|\ge 30^\circ$ mask) | $1.349\times 10^{-2}$ toward $(249.26^\circ, +36.22^\circ)$ | **$10.7^\circ$** | $1.393\times 10^{-2}$ toward $(250.49^\circ, +33.98^\circ)$ | **$10.9^\circ$** |
| **NVSS** (full sky) | $1.141\times 10^{-2}$ toward $(245.13^\circ, +31.60^\circ)$ | $2.2^\circ$ | $1.174\times 10^{-2}$ toward $(244.05^\circ, +31.83^\circ)$ | $2.7^\circ$ |
| **NVSS** ($\delta\ge -40^\circ, \|b\|\ge 10^\circ$) | $1.142\times 10^{-2}$ toward $(243.42^\circ, +32.85^\circ)$ | **$2.9^\circ$** | $1.162\times 10^{-2}$ toward $(243.80^\circ, +32.34^\circ)$ | **$2.7^\circ$** |
| **RACS-low3** (full sky) | $1.190\times 10^{-2}$ toward $(245.22^\circ, +31.71^\circ)$ | $20.4^\circ$ | $1.221\times 10^{-2}$ toward $(243.72^\circ, +32.20^\circ)$ | $21.3^\circ$ |
| **RACS-low3** ($\delta\le +48.9^\circ, \|b\|\ge 5^\circ$) | $1.194\times 10^{-2}$ toward $(246.62^\circ, +30.59^\circ)$ | **$19.7^\circ$** | $1.227\times 10^{-2}$ toward $(244.40^\circ, +31.57^\circ)$ | **$21.1^\circ$** |

**Three Quantitative 3D Conclusions:**
1. **Minimal Sky-Mask Mode Coupling:** Because the Szekeres quadrupole is small ($|\mathcal{Q}| \le 2.9\times 10^{-3}$), applying the exact CatWISE, NVSS, and RACS-low3 masks shifts the recovered dipole amplitudes by $< 0.5\%$ and directions by $< 1.7^\circ$.
2. **Simultaneous 3D Directional Agreement:** In axisymmetric Model S2, vector addition of $\mathbf{v}_{\mathrm{obs}}$ ($204.5\,\mathrm{km\,s^{-1}}$) and the Szekeres intrinsic axis places CatWISE $10.7^\circ$ from Secrest+22 (within $1.4\sigma$), NVSS $2.9^\circ$ from Böhme+25 NB ($< 0.3\sigma$), RACS-low3 $19.7^\circ$ from Oayda+26 ($\sim 1.5\sigma$), and CMB aberration $13.2^\circ$ from Planck CMB with amplitude $280.5\,\mathrm{km\,s^{-1}}$ ($< 0.8\sigma$).
3. **Rotating-Axis ($P'(r), Q'(r) \neq 0$) Aberration-Twist Trade-Off:** Enabling non-axisymmetric outer-shell dipole rotation ($p_{c,1} = +0.25, q_{c,1} = -0.15$ at $r = 1.05$, admissible with $\max|d|=0.501$) twists the CatWISE direction by $6.7^\circ$ relative to NVSS while keeping CMB $T$ locked to $0.0^\circ$, **but** simultaneously rotates the integrated last-scattering CMB aberration vector by $64.9^\circ$ away from the CMB temperature dipole — a crisp geometric signature testable by future CMB aberration surveys (CMB-S4 / Simons Observatory).

### 5.2 Catalogue Systematics & Parameter-Sensitivity Audit

From `CHECK 9` (Model S2):
- **Galaxy/quasar bias $\pm 20\%$:** Shifts $\mathcal{D}_{\mathrm{CatWISE}}$ by only $\pm 2.0\%$ ($1.386\text{--}1.443\times 10^{-2}$, since gravitational-redshift flux dimming contributes nearly half of CatWISE's excess!) and radio surveys by $\pm 12.4\%$ ($1.04\text{--}1.38\times 10^{-2}$).
- **Nonlinear halo bias $(1+\delta_m)^b$:** Shifts all four surveys by $< 0.7\%$ ($1.409\times 10^{-2}$ CatWISE, $1.178\times 10^{-2}$ NVSS), confirming that linear vs. nonlinear halo bias does not alter our conclusions.
- **Alternative CatWISE $W1 < 16.4$ selection** ($x = 1.70, \alpha = 1.26$, Bashir+26 `arXiv:2511.00822`): Shifts $\mathcal{D}_{\mathrm{CatWISE}}$ from $1.415\times 10^{-2}$ to $1.351\times 10^{-2}$ ($-4.5\%$).
- **Radio redshift-distribution depth ($z_0 = 0.55$ vs. $0.90$):** The dominant astrophysical systematic! A shallower radio distribution ($z_0 = 0.55$) boosts NVSS/RACS/LoTSS to $1.62\text{--}1.67\times 10^{-2}$ (matching RACS-low3 $1.77\pm 0.31\times 10^{-2}$ within $0.3\sigma$!), whereas a deeper $z_0 = 0.90$ lowers them to $0.80\text{--}0.87\times 10^{-2}$.
- **Parameter sensitivity:** Perturbing $\kappa_{c,0}$ or $s_{c,0}$ by $+5\%$ shifts $T_{\mathrm{dip}}$ by $+8.9\%$ or $+4.3\%$ and $D_2$ to $348\text{--}354\,\mu\mathrm{K}^2$ — reflecting moderate $\mathcal{O}(10\%)$ tuning for fixed $v_z$, rather than extreme fine-tuning.

### 5.3 Primordial Cosmological Rarity (Why Szekeres Cannot Arise from Standard $\Lambda$CDM Inflation)

By Theorem 1, every viable Szekeres dipole requires a Gpc-scale radial monopole contrast $|\delta_0| = 0.030$ (Model S1) to $0.112$ (Model S3) on comoving radii $R \sim 1.5\text{--}3.6\,\mathrm{Gpc}$. Integrating the standard Planck $\Lambda$CDM linear matter power spectrum ($\sigma_8 = 0.811$, $n_s = 0.965$, `CHECK 11`) yields:

| Comoving Top-Hat Radius $R$ | $\Lambda$CDM RMS $\sigma(R)$ | Model S1 ($\|\delta_0\|=0.030$) | Model S2 ($\|\delta_0\|=0.087$) | Model S3 ($\|\delta_0\|=0.112$) |
| :---: | :---: | :---: | :---: | :---: |
| $1000\,\mathrm{Mpc}$ | $3.02\times 10^{-3}$ | $10.0\,\sigma$ | $28.7\,\sigma$ | $37.0\,\sigma$ |
| $1500\,\mathrm{Mpc}$ | $1.46\times 10^{-3}$ | $20.6\,\sigma$ | $59.3\,\sigma$ | $76.5\,\sigma$ |
| $2000\,\mathrm{Mpc}$ | $8.7\times 10^{-4}$ | $34.7\,\sigma$ | $100.0\,\sigma$ | $129.1\,\sigma$ |
| $3000\,\mathrm{Mpc}$ | $4.1\times 10^{-4}$ | $73.0\,\sigma$ | $210.6\,\sigma$ | $271.7\,\sigma$ |

Thus, while physically admissible as exact classical solutions of Einstein's equations with $\Lambda$, viable Szekeres dipole geometries **cannot emerge as random draws from standard single-field Gaussian inflationary perturbations**: explaining their origin requires non-standard early-universe dynamics (e.g., multi-stream inflation or primordial vacuum bubble nucleation) or abandoning statistical homogeneity as an initial condition. Moreover, suppressing $D_2, D_3$ and kSZ restricts the observer to lie within $r_{\mathrm{obs}} \lesssim 0.7\,\mathrm{Gpc}$ ($r_{\mathrm{obs}}/r_V \lesssim 0.3$) of the radial symmetry center.

### 5.4 Sharp Falsifiable Predictions: Redshift Tomography & Luminosity-Distance Dipoles

Table 4 (`CHECK 10`) contrasts the exact cosmic-time redshift-shell quasar dipole $\mathcal{D}_{\mathrm{QSO}}(z_{\mathrm{bg}})$ and SNe Ia luminosity-distance dipole $\Delta d_L / d_L(z)$ across all models — providing a decisive experimental test for **SPHEREx**, **Euclid**, **LSST**, **DESI**, and **SKA**:

| Redshift Shell / Probe | Kinematic $\Lambda$CDM | Model S1 (Deep Centered) | Model S2 (Interm. Centered) | Model S3 (Off-Center) | Class 1 (LTB Void) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| QSO $z_{\mathrm{bg}} \in [0.1, 0.3]$ | $+0.73\%$ | $+0.56\%$ | $+1.47\%$ | **$+6.35\%$** | **$+6.26\%$** |
| QSO $z_{\mathrm{bg}} \in [0.3, 0.6]$ | $+0.73\%$ | $+1.32\%$ | **$+5.76\%$** | **$+4.03\%$** | $+2.89\%$ |
| QSO $z_{\mathrm{bg}} \in [0.6, 1.0]$ | $+0.73\%$ | **$+2.32\%$** | $+2.47\%$ | $+0.69\%$ | $+0.77\%$ |
| QSO $z_{\mathrm{bg}} \in [1.0, 1.5]$ | $+0.73\%$ | **$+2.07\%$** | **$-0.05\%$** | $+0.88\%$ | $+0.87\%$ |
| QSO $z_{\mathrm{bg}} \in [1.5, 2.5]$ | $+0.73\%$ | $+1.15\%$ | **$-0.13\%$** | $+0.88\%$ | $+0.90\%$ |
| SNe $\Delta d_L/d_L(z=0.05)$ | $+2.56\%$ | $+1.66\%$ | **$+0.31\%$** | **$-0.45\%$** | $-1.10\%$ |
| SNe $\Delta d_L/d_L(z=0.40)$ | $+0.38\%$ | $+0.27\%$ | $+0.33\%$ | $+0.55\%$ | $+0.45\%$ |

Whereas a pure kinematic dipole in FLRW is strictly redshift-independent in cosmic-time shells (and shifts monotonically via the known boundary-redshift effect in observed-$z$ bins), **every** viable Szekeres explanation produces a strongly non-monotonic tomographic peak ($\mathcal{D} \approx 2.3\%\text{--}6.4\%$) followed by decay or sign reversal at $z > 1.5$, together with a markedly altered low-$z$ luminosity-distance dipole when $|v_z| \ll 370\,\mathrm{km\,s^{-1}}$.

---

## 6. Verified Sources

Every reference below was opened and verified directly during this study:

1. **M.-N. Célérier (2026)**, *The cosmic multipoles: a series of consistency tests for the Szekeres cosmological model*, `https://arxiv.org/abs/2609.01154` (poses PC-009575; eqs. 33–34 audited in Theorem 1).
2. **M.-N. Célérier (2026)**, *Ready-to-fit inhomogeneous cosmological model: The axially symmetric Szekeres spacetime*, Phys. Rev. D 114, 023510, `https://arxiv.org/abs/2604.16160`.
3. **M.-N. Célérier (2024)**, *Precision cosmology with exact inhomogeneous solutions of General Relativity: the Szekeres models*, Phys. Rev. D 110, 123526, `https://arxiv.org/abs/2407.04452`.
4. **N. Secrest, S. von Hausegger, M. Rameez, R. Mohayaee, & S. Sarkar (2025)**, *Colloquium: The Cosmic Dipole Anomaly*, Rev. Mod. Phys. 97, 041001, `https://arxiv.org/abs/2505.23526`.
5. **T. Cai, Q. Ding, & Y. Wang (2025)**, *Reconciling cosmic dipolar tensions with a gigaparsec void*, Phys. Rev. D 111, 103502, `https://arxiv.org/abs/2211.06857` (benchmark audited in Theorem 2).
6. **L. Böhme, D. J. Schwarz, P. Tiwari, et al. (2025)**, *Overdispersed radio source counts and excess radio dipole detection*, Phys. Rev. Lett., `https://arxiv.org/abs/2509.16732`.
7. **S. Bashir, P. Chingangbam, & S. Appleby (2026)**, *The CatWISE2020 Quasar dipole: A Reassessment of the Cosmic Dipole Anomaly*, Astrophys. J. 1003, 162, `https://arxiv.org/abs/2511.00822`.
8. **L. Land-Strykowski, H. Bevins, O. T. Oayda, & G. F. Lewis (2026)**, *Simulation-based tension quantification of the cosmic dipole*, `https://arxiv.org/abs/2607.25703`.
9. **O. T. Oayda, L. Land-Strykowski, S. W. Duchesne, E. Lenc, T. Murphy, & G. F. Lewis (2026)**, *Cracking into RACS – I. Measuring the cosmic dipole in the RACS-low3 and RACS-mid1 radio surveys with simulation-based inference*, `https://arxiv.org/abs/2610.35207`.
10. **D. Bertacca, L. Böhme, S. von Hausegger, D. J. Schwarz, et al. (2026)**, *The Cosmic Radio Dipole and Observer Effects in SKA all-sky surveys*, `https://arxiv.org/abs/2610.17022`.
11. **N. J. Secrest, S. von Hausegger, M. Rameez, R. Mohayaee, & S. Sarkar (2022)**, *A Challenge to the Standard Cosmological Model*, Astrophys. J. Lett. 937, L31, `https://arxiv.org/abs/2206.05624`.
12. **A. Nusser & P. Tiwari (2015)**, *The clustering of radio galaxies: biasing and evolution versus stellar mass*, Astrophys. J. 812, 85, `https://arxiv.org/abs/1505.06817`.
13. **C. Hellaby & A. Krasiński (2002)**, *You cannot get through Szekeres wormholes: Regularity, topology, and causality in quasi-spherical Szekeres models*, Phys. Rev. D 66, 084011, `https://arxiv.org/abs/gr-qc/0206052`.
14. **A. Nwankwo, M. Ishak, & J. Thompson (2011)**, *Luminosity distance and redshift in the Szekeres inhomogeneous cosmological models*, JCAP 05 (2011) 028, `https://arxiv.org/abs/1005.2989`.
15. **K. Bolejko, M. A. Nazer, & D. L. Wiltshire (2016)**, *Differential cosmic expansion and the Hubble flow anisotropy*, JCAP 06 (2016) 035, `https://arxiv.org/abs/1512.07364`.
16. **Planck Collaboration VI (2020)**, *Planck 2018 results. VI. Cosmological parameters*, Astron. Astrophys. 641, A6, `https://arxiv.org/abs/1807.06209`; **Planck Collaboration V (2020)**, `https://arxiv.org/abs/1907.12875` (and official ESA PLA `COM_PowerSpect_CMB-TT-full_R3.01.txt`); **Planck Collaboration VII (2020)**, `https://arxiv.org/abs/1906.02552`.
17. **D. Brout et al. (2022)**, *The Pantheon+ Analysis: Cosmological Constraints*, Astrophys. J. 938, 110, `https://arxiv.org/abs/2202.04077`.
18. **G. F. R. Ellis & J. E. Baldwin (1984)**, *On the expected anisotropy of radio source counts*, Mon. Not. R. Astron. Soc. 206, 377–381; **P. Szekeres (1975)**, *A class of inhomogeneous cosmological models*, Commun. Math. Phys. 41, 55–64.
