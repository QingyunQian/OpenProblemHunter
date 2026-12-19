# First-Principles Dissipative Nonlocal Metallic Electrodynamics for Strongly Evanescent TE Wave Reflection and Metallic Casimir Forces (PC-002390)

## Executive Summary & Main Verdict (Negative / No-Go Result)

> **Result Type — Partial (Negative) Result:** We derive first-principles, dissipative, causal, spatially nonlocal linear metallic responses—semiclassical **Boltzmann–Chambers (BC)** and gauge-invariant quantum **Lindhard–Mermin / Kliewer–Fuchs (KF)**—coupled to exact **specular half-space**, **specular finite-slab** ($D = 2.5\,\mathrm{cm}$), and **diffuse Wiener–Hopf (WH)** surface boundary prescriptions. In both benchmark regimes, these microscopic nonlocal responses **reduce essentially to local Drude theory** and do **not** reproduce either Dhital et al.'s (2026) reported $8.9\%\text{--}41.3\%$ amplitude excess (or positive $\operatorname{Im} B_x^{(r)}$) or the three precision Au–Au Casimir-force datasets. Both the **$8.9\%\text{--}41.3\%$ amplitude discrepancy** and the **Au–Au Casimir discrepancy remain unexplained** by the derived microscopic nonlocal responses.

We evaluate the exact predictions of this unified microscopic theory across both required experimental regimes:

1. **Strongly evanescent low-frequency TE reflection ($10^7 < c k_\parallel/\omega < 10^9$):** All 150 complex reflected lateral magnetic-field measurements $B_x^{(r)}(f, h, x)$ ($f \in \{12, 15, 20, 25, 50\}\,\mathrm{Hz}$, $h \in \{42, 46, 50, 56, 62\}\,\mathrm{mm}$, $x \in \{42, 46, 50, 54, 58, 62\}\,\mathrm{mm}$) and all 60 directly measured phase points of Dhital et al. (2026) [Phys. Rev. A **114**, 062805 (2026), arXiv:2611.25856].
2. **Precision metallic Casimir-force experiments ($10^2 < c k_\parallel/\omega < 10^4$):** Exact Lifshitz-theory evaluation with the **exact same** microscopic nonlocal response across three Au–Au benchmark datasets spanning $0.162\text{--}4.900\,\mu\mathrm{m}$: Decca et al. (2007) [30 points, $95\%$ CL], Liu et al. (2019) [30 points, $67\%$ CL], and Bimonte et al. (2021) [all 40 points, asymmetric $95\%$ CL].

### Principal Scientific Conclusions (Unconditional Theory vs. Sign-Conditional Data Comparisons)

To keep theoretical theorems strictly separated from experimental phase-convention assumptions, we distinguish **unconditional results** (independent of Dhital et al.'s reported phase sign) from **sign-conditional comparisons** (which hold *only* if Dhital et al.'s reported positive $\varphi^{(r)}$ and $\operatorname{Im} B_x^{(r)}$ are taken at face value in the $\exp(-i\omega t)$ convention):

* **Unconditional — First-Principles Nonlocal Response & Surface Prescriptions:** Both $\varepsilon_T^{\mathrm{BC}}(\omega, q)$ and $\varepsilon_T^{\mathrm{KF}}(\omega, q)$ are holomorphic in the upper half-plane $\operatorname{Im}\omega > 0$, obey exact Onsager reality symmetry $\varepsilon_T(-\omega^*, q) = \varepsilon_T^*(\omega, q)$, satisfy strict passivity $\operatorname{Im}\varepsilon_T(\omega, q) > 0$ for all $\omega > 0, q \ge 0$, obey the Kramers–Kronig dispersion relations and exact $f$-sum rule $\frac{2}{\pi}\int_0^\infty \omega\operatorname{Im}[\varepsilon_T(\omega, q) - 1]\,d\omega = \omega_p^2$, and reduce identically to local Drude theory as $q \to 0$. The sole microscopic $1/\omega^2$ double pole in $\varepsilon_T^{\mathrm{KF}}(\omega, q)$ is equilibrium quantum Landau orbital diamagnetism $\chi_L = -\omega_p^2 / (4 k_F^2 c^2) = -1.8972 \times 10^{-6}$ (Cu) and $-3.5561 \times 10^{-6}$ (Au), which produces a static reflection amplitude $|r_{\mathrm{TE}}(0, k_\parallel)| \approx |\chi_L|/2 \sim 10^{-6}$—six orders of magnitude too small to alter either regime.
* **Unconditional — Universal Passivity Bounds (Theorems 1–3, analytical statements):** In the $\exp(-i\omega t)$ convention, Poynting's theorem proves that **every passive linear planar medium**—local or nonlocal, magnetic or nonmagnetic, arbitrary thickness, arbitrary surface scattering—must obey $\operatorname{Im} R_s(\omega, k_\parallel) \ge 0$ for all real evanescent wave numbers $k_\parallel > \omega/c$ (clarifying the scope of Gralak et al. (2015)). For any passive nonmagnetic medium ($\operatorname{Re}\varepsilon_T \le 1$, $\operatorname{Im}\varepsilon_T \ge 0$), $R_s$ lies inside the second-quadrant quarter-disk $\mathcal{Q}_2 = \{\operatorname{Re} z \le 0,\, 0 \le \operatorname{Im} z \le 1,\, |z| \le 1\}$, yielding a sharp analytic upper bound $\sup_{0 \le \operatorname{Im} R_s \le 1} \operatorname{Im} B_x^{(r)}(h, x) \in [0.0376,\, 21.2532]\,\mathrm{nT}$.
* **Sign-Conditional — Confrontation of Theorems 2–3 with Reported $\operatorname{Im} B_x^{(r)} > 0$:** *If* Dhital et al.'s reported positive $\operatorname{Im} B_x^{(r)} \in [+19.16,\, +108.74]\,\mathrm{nT}$ is taken at face value in the $\exp(-i\omega t)$ convention, it exceeds the nonmagnetic passive supremum by **$4.1\times\text{--}649.1\times$ at $12\,\mathrm{Hz}$** and by **$116.8\sigma\text{--}405.5\sigma$ at $50\,\mathrm{Hz}$**, and the convex linear-programming obstruction (with analytical high-$k$ tail bound $\le 1.57 \times 10^{-66} M\,\mathrm{nT}$ for $k_\parallel > 2000\,\mathrm{m}^{-1}$) excludes passive reflection functions with $0 \le \operatorname{Im} R_s \le M = 10^6$ at **$\ge 18.56\sigma$ ($12\,\mathrm{Hz}$) to $\ge 101.71\sigma$ ($50\,\mathrm{Hz}$)**. These violation ratios and $\sigma$-level exclusions **depend directly on taking the reported sign of $\operatorname{Im} B_x^{(r)}$ at face value**.
* **Unconditional — Microscopic Scale Separation & Magnitude Deficit in Regime A (Dhital et al. 2026):** At $12\text{--}50\,\mathrm{Hz}$ in Cu ($\ell = v_F/\gamma = 81.35\,\mathrm{nm}$, skin depth $\delta = 9.38\text{--}19.15\,\mathrm{mm}$, $\ell/\delta \in [4.25, 8.67]\times 10^{-6}$), first-principles nonlocality shifts $R_s$ from local Drude by only $1.32\text{--}3.39 \times 10^{-12}$ (specular BC & hydrodynamic, $\mathcal{O}((\ell/\delta)^2)$), $4.14\text{--}5.05 \times 10^{-7}$ (diffuse Wiener–Hopf, $\mathcal{O}(\ell/\delta)$), and $2.09\text{--}3.52 \times 10^{-7}$ (quantum KF Landau diamagnetism, $\mathcal{O}(|\chi_L|)$). Consequently, all first-principles nonlocal models reproduce local Drude to $< 10^{-3}\,\mathrm{nT}$ and **fail to reproduce the reported $|B_x^{(r)}|$ magnitudes** (sign-independent: $\chi^2/\mathrm{dof}(|B_x^{(r)}|) = 64.9$, relative $|B_x^{(r)}|$ excess $[+8.9\%, +41.3\%]$; $\chi^2/\mathrm{dof}(\operatorname{Re} B_x^{(r)}) = 21.1$; and, sign-conditionally, $\chi^2/\mathrm{dof}(\operatorname{Im} B_x^{(r)}) = 10905.6$, median $|\Delta\varphi| = 43.29^\circ$). The **$8.9\%\text{--}41.3\%$ amplitude discrepancy remains unexplained** by these microscopic nonlocal responses.
* **Phase-Convention Hypothesis & Finite-Plate Check (Non-Conclusive on Amplitude):**
  1. Direct real-time solution of Faraday's law ($L\dot{I} + RI = -\dot{\Phi}$) shows that finite resistance makes the induced eddy currents and reflected lateral field $B_x^{(r)}(t) = |B_x^{(r)}|\cos(\omega_d t + \theta_{\mathrm{lead}})$ **physically lead** the ideal-conductor reflection by a positive angle $\theta_{\mathrm{lead}} \in (+11^\circ, +34^\circ)$. In the SR830 DSP lock-in amplifier's standard $e^{+i\omega_d t}$ convention, phase lead is positive ($\theta_{\mathrm{SR830}} = +\theta_{\mathrm{lead}} > 0$), whereas in the Maxwell $\exp(-i\omega_d t)$ phasor convention the corresponding phase is $\varphi_{\mathrm{Maxwell}}^{(r)} = -\theta_{\mathrm{SR830}} < 0$. However, in Sec. IV of arXiv:2611.25856, Dhital et al. explicitly state: *"The sign and value of the phase measured by the Lock-in amplifier were tested and confirmed by measuring voltages and currents of $RC$ and $RL$ electric circuits with known values of $R$, $L$ and $C$."* Because their published text does not report the numerical signs from that test or specify whether the expected $RC$/$RL$ reference signs were defined in $e^{+i\omega t}$ or $e^{-i\omega t}$, we **cannot** establish from their stated procedure where a minus sign would be lost. We therefore present $\varphi_{\mathrm{Maxwell}}^{(r)} = -\theta_{\mathrm{SR830}}$ strictly as a **data-consistent phase-convention hypothesis**, not as an established error in their analysis. Under that hypothesis, the 150-point median phase residual drops from **$43.29^\circ$ to $0.98^\circ$**, the 60-point Fig. 5 phase $\chi^2/\mathrm{dof}$ drops by **$1642\times$** ($22824.1 \to 13.9$), and $\chi^2/\mathrm{dof}(\operatorname{Im} B_x^{(r)})$ drops by **$120.6\times$** ($10905.6 \to 90.4$)—yet the **$8.9\%\text{--}41.3\%$ amplitude deficit in $|B_x^{(r)}|$ remains completely unexplained**.
  2. An exact 3D axisymmetric partial-element equivalent-circuit (PEEC) eddy-current calculation for a thick copper disk ($D = 2.5\,\mathrm{cm}$, $R = 16.9\,\mathrm{cm}$ matching the $30\times 30\,\mathrm{cm}^2$ plate area) shows that finite lateral plate truncation shifts $|B_x^{(r)}|$ by only $+0.13\%$ to $+1.24\%$ and $\varphi$ by $+0.16^\circ$ to $+0.28^\circ$, indicating that lateral plate-edge truncation alone cannot account for the $8.9\%\text{--}41.3\%$ amplitude discrepancy.
* **Unconditional — Negative Result in Regime B (Metallic Casimir Benchmarks):** Evaluated with the exact same microscopic nonlocal response in Lifshitz theory, first-principles spatial dispersion shifts the Casimir interaction slightly **downward** (away from the Au–Au data) relative to local Drude: by **$-0.002\%$ to $-0.074\%$** for specular BC and quantum KF, and by **$-0.003\%$ to $-0.354\%$** for diffuse Wiener–Hopf. All derived causal microscopic models remain strongly excluded alongside local Drude across Decca et al. (2007) [$\chi^2/\mathrm{dof} = 66.14\text{--}72.06$, $0/30$ in $95\%$ band], Liu et al. (2019) [$\chi^2/\mathrm{dof} = 6.47\text{--}7.03$, $7\text{--}8/30$ in $67\%$ band], and Bimonte et al. (2021) [$\chi^2/\mathrm{dof} = 27.99\text{--}28.04$, $0/40$ in $95\%$ band]. The **Au–Au Casimir discrepancy remains unexplained** by these microscopic nonlocal responses.
* **Unconditional — Passivity Violation & Dual-Regime Failure of Phenomenological KM Models (Theorem 4):** The phenomenological nonlocal permittivity of Klimchitskaya & Mostepanenko (2022) [Phys. Rev. A **105**, 012805] matches all three Au–Au Casimir benchmarks ($30/30$, $30/30$, $40/40$ in band; $\chi^2/\mathrm{dof} = 0.22, 0.18, 1.30$) precisely because of its ad hoc $1/\omega^2$ transverse double pole, which mimics the lossless plasma model. However, it **violates passivity** ($\operatorname{Im}\varepsilon_T^{\mathrm{KM}}(\omega, k) < 0$ for all $k > k_c = \gamma/v^{\mathrm{Tr}}$, where $k_c = 1.992 \times 10^7\,\mathrm{m}^{-1} < \omega_p/c = 4.561 \times 10^7\,\mathrm{m}^{-1}$ in Au) AND **fails strongly** on the sign-independent $|B_x^{(r)}|$ magnitudes in the Dhital et al. regime ($\chi^2/\mathrm{dof}(|B_x^{(r)}|) = 845.5$, $+41.4\%$ to $+117.3\%$ excess, $\varphi \approx 0.00^\circ$), turning copper into an almost lossless Meissner mirror ($R_s^{\mathrm{KM}} = -0.99999850 + \mathcal{O}(10^{-15})i$).

All analytical theorems, dispersion relations, surface impedances, Sommerfeld integrals, Lifshitz sums, LP bounds, and experimental comparisons are deterministically verified with zero warnings (`python3 -W error -B`) in [verify_all.py](verify_all.py) (runtime $13.82\,\mathrm{s}$ single-threaded; verbatim log in [verification_output.txt](verification_output.txt)).

---

## 1. Electrodynamic Formulation & Exact Sommerfeld Integral

### 1.1 Geometry and Time-Harmonic Convention

Following Dhital et al. (2025, 2026), we adopt SI units and the physics time-harmonic convention
$$
\mathbf{F}(\mathbf{r}, t) = \operatorname{Re}\!\left[\mathbf{F}(\mathbf{r}, \omega)\, e^{-i\omega t}\right], \qquad \omega > 0.
$$
A planar copper plate of thickness $D = 2.5\,\mathrm{cm}$ (approximated laterally as an infinite slab in $z \in [-D, 0]$; finite lateral size is analyzed separately in Section 5.3(b)) lies below vacuum ($z > 0$). A point vertical magnetic dipole oscillates at frequency $f_d = \omega_d/(2\pi) \in [12, 50]\,\mathrm{Hz}$ at $\mathbf{r}_0 = (0, 0, h)$ with height $h \in [42, 62]\,\mathrm{mm}$:
$$
\mathbf{m}_e(t) = \operatorname{Re}\!\left[\mathbf{m}_e\, e^{-i\omega_d t}\right], \qquad \mathbf{m}_e = (0, 0, -m_0^e), \qquad m_0^e = 2.98 \times 10^{-3}\,\mathrm{A\cdot m^2}.
$$
The sensor sits at $\mathbf{r}_s = (x, 0, h)$ with equal height $h$ and lateral separation $x \in [42, 62]\,\mathrm{mm}$, oriented along $\hat{\mathbf{x}}$ to measure the lateral reflected magnetic field $B_x^{(r)}(\omega_d; x, h)$. Because the emitter and sensor share the same $z$-coordinate ($z_s = h$), the direct vacuum dipole field has strictly zero $x$-component at $(x, 0, h)$:
$$
B_x^{(\mathrm{dir})}(x, 0, h) = \frac{\mu_0}{4\pi}\frac{3 m_{e,z} x (z_s - h)}{[x^2 + (z_s - h)^2]^{5/2}}\bigg|_{z_s=h} = 0.
$$

### 1.2 Exact Derivation of $B_x^{(r)}$ from Maxwell's Equations

In vacuum ($z > 0$), Maxwell's equations for a harmonic magnetic dipole $\mathbf{M}(\mathbf{r}) = \mathbf{m}_e \delta^{(3)}(\mathbf{r} - \mathbf{r}_0)$ read
$$
\nabla \times \mathbf{E} = i\omega\mu_0(\mathbf{H} + \mathbf{M}), \qquad \nabla \times \mathbf{H} = -i\omega\varepsilon_0 \mathbf{E}, \qquad \mathbf{B} = \mu_0(\mathbf{H} + \mathbf{M}).
$$
Because $\mathbf{m}_e \parallel \hat{\mathbf{z}}$ is purely vertical, the radiated electric field is strictly azimuthal ($E_z \equiv 0$, purely **transverse-electric / s-polarized**). Introducing the vertical magnetic Hertz potential $\boldsymbol{\Pi}_m = \Pi_m(\mathbf{r})\hat{\mathbf{z}}$ via
$$
\mathbf{E} = i\omega\mu_0 \nabla \times (\Pi_m \hat{\mathbf{z}}), \qquad \mathbf{H} = \nabla(\partial_z \Pi_m) + k_d^2 \Pi_m \hat{\mathbf{z}} - \mathbf{M}, \qquad k_d \equiv \frac{\omega_d}{c},
$$
the scalar potential satisfies $(\nabla^2 + k_d^2)\Pi_m = -m_{e,z}\delta^{(3)}(\mathbf{r} - \mathbf{r}_0) = +m_0^e \delta^{(3)}(\mathbf{r} - \mathbf{r}_0)$ for $z > 0$. By the Weyl identity,
$$
\frac{e^{i k_d |\mathbf{r} - \mathbf{r}_0|}}{4\pi |\mathbf{r} - \mathbf{r}_0|} = \int \frac{d^2\mathbf{k}_\parallel}{(2\pi)^2}\, \frac{i}{2 k_{z0}}\, e^{i\mathbf{k}_\parallel \cdot \boldsymbol{\rho} + i k_{z0}|z - h|}, \qquad k_{z0} = \sqrt{k_d^2 - k_\parallel^2} = i q, \quad q = \sqrt{k_\parallel^2 - k_d^2} > 0\text{ for }k_\parallel > k_d,
$$
the incident potential for $0 < z < h$ is
$$
\Pi_m^{(\mathrm{inc})}(\boldsymbol{\rho}, z) = -m_0^e \int \frac{d^2\mathbf{k}_\parallel}{(2\pi)^2}\, \frac{1}{2 q}\, e^{i\mathbf{k}_\parallel \cdot \boldsymbol{\rho} - q(h - z)}.
$$
For each plane-wave component $\mathbf{k}_\parallel = (k_x, k_y)$ of wave number $k_\parallel = |\mathbf{k}_\parallel|$, the TE electric field is $\mathbf{E}_\parallel = i\omega\mu_0 (i\mathbf{k}_\parallel \times \hat{\mathbf{z}}) \Pi_m$. Defining the s-polarized (TE) electric-field reflection amplitude $R_s(\omega, k_\parallel)$ at $z = 0^+$ by
$$
\mathbf{E}_\parallel(\mathbf{k}_\parallel, z) = \mathbf{E}_0 \left(e^{-i k_{z0} z} + R_s(\omega, k_\parallel) e^{+i k_{z0} z}\right) = \mathbf{E}_0 \left(e^{+q z} + R_s(\omega, k_\parallel) e^{-q z}\right) \qquad (k_\parallel > k_d),
$$
the reflected Hertz potential for $z > 0$ is obtained by multiplying each incident downward mode by $R_s(\omega_d, k_\parallel) e^{-2 q h}$:
$$
\Pi_m^{(\mathrm{r})}(\boldsymbol{\rho}, z) = -m_0^e \int \frac{d^2\mathbf{k}_\parallel}{(2\pi)^2}\, \frac{R_s(\omega_d, k_\parallel)}{2 q}\, e^{i\mathbf{k}_\parallel \cdot \boldsymbol{\rho} - q(z + h)}.
$$
Evaluating $B_x^{(r)} = \mu_0 \partial_x \partial_z \Pi_m^{(r)}$ at $\boldsymbol{\rho} = (x, 0)$, $z = h$, and using the exact Bessel identity $\int_0^{2\pi} \frac{d\phi}{2\pi} (i\cos\phi) e^{i k_\parallel x \cos\phi} = -J_1(k_\parallel x)$:
$$
\partial_x \partial_z \Pi_m^{(r)}(x, 0, h) = -m_0^e \int_0^\infty \frac{k_\parallel\, dk_\parallel}{2\pi}\, \frac{R_s}{2 q}\, (-q)\, e^{-2 q h} \int_0^{2\pi} \frac{d\phi}{2\pi}\, (i k_\parallel \cos\phi) e^{i k_\parallel x \cos\phi} = -\frac{m_0^e}{4\pi} \int_0^\infty k_\parallel^2 J_1(k_\parallel x)\, R_s(\omega_d, k_\parallel)\, e^{-2 h q}\, dk_\parallel.
$$
Multiplying by $\mu_0$ gives the exact Sommerfeld integral (matching Eq. (5) of Dhital et al. (2026) with zero ambiguity):
$$
\boxed{B_x^{(r)}(\omega_d; x, h) = -\frac{\mu_0 m_0^e}{4\pi} \int_0^\infty k_\parallel^2\, J_1(k_\parallel x)\, R_s(\omega_d, k_\parallel)\, e^{-2 h \sqrt{k_\parallel^2 - k_d^2}}\, dk_\parallel.}
\tag{1.1}
$$

**Crucial Sign Check (Ideal Conductor Limit):** For a perfect electric conductor ($E_\parallel|_{z=0} = 0$), $R_s = -1$. Substituting $R_s = -1$ and $k_d \to 0$ into (1.1) and using the exact Weber–Lipschitz identity $\int_0^\infty k^2 J_1(k x) e^{-2 h k}\, dk = \frac{6 h x}{(x^2 + 4 h^2)^{5/2}} > 0$ yields
$$
B_x^{(r,\mathrm{PEC})}(x, h) = +\frac{\mu_0 m_0^e}{4\pi}\, \frac{6 h x}{(x^2 + 4 h^2)^{5/2}} > 0,
$$
which agrees identically with the lateral field at $(x, 0, h)$ of the antiparallel image dipole $\mathbf{m}_{\mathrm{img}} = (0, 0, +m_0^e)$ at $(0, 0, -h)$.

**Dominant Evanescent Band:** For $f_d \in [12, 50]\,\mathrm{Hz}$, $k_d = \omega_d/c \in [2.52 \times 10^{-7},\, 1.05 \times 10^{-6}]\,\mathrm{m}^{-1}$, whereas the geometric factor $k_\parallel^2 J_1(k_\parallel x) e^{-2 h k_\parallel}$ peaks around $k_\parallel \sim 1/h \approx 20\,\mathrm{m}^{-1}$. Suite 3 of [verify_all.py](verify_all.py) confirms that at $h = x = 50\,\mathrm{mm}$, $95\%$ of the spectral integrand magnitude sits in:
* $f = 12\,\mathrm{Hz}$: $k_\parallel \in [8.1, 54.6]\,\mathrm{m}^{-1}$, i.e., $c k_\parallel / \omega \in [3.22 \times 10^7,\, 2.17 \times 10^8]$;
* $f = 25\,\mathrm{Hz}$: $k_\parallel \in [8.4, 56.6]\,\mathrm{m}^{-1}$, i.e., $c k_\parallel / \omega \in [1.60 \times 10^7,\, 1.08 \times 10^8]$;
* $f = 50\,\mathrm{Hz}$: $k_\parallel \in [8.6, 57.8]\,\mathrm{m}^{-1}$, i.e., $c k_\parallel / \omega \in [8.21 \times 10^6,\, 5.52 \times 10^7]$.

Propagating waves ($k_\parallel \le k_d$) contribute $< 10^{-23}$ of the integral; the signal is $100\%$ dominated by deep TE evanescent modes.

---

## 2. First-Principles Microscopic Nonlocal Dielectric Response

In an isotropic homogeneous bulk metal, linear current response to an electromagnetic field of wave vector $\mathbf{q}$ ($q = |\mathbf{q}|$) and frequency $\omega$ decomposes into longitudinal ($\mathbf{E}_L \parallel \mathbf{q}$) and transverse ($\mathbf{E}_T \perp \mathbf{q}$) parts:
$$
\varepsilon_{ij}(\omega, \mathbf{q}) = \varepsilon_L(\omega, q)\frac{q_i q_j}{q^2} + \varepsilon_T(\omega, q)\left(\delta_{ij} - \frac{q_i q_j}{q^2}\right), \qquad \varepsilon_\alpha(\omega, q) = \varepsilon_b(\omega) + \frac{i}{\varepsilon_0 \omega}\sigma_\alpha(\omega, q), \quad \alpha \in \{L, T\},
$$
where $\varepsilon_b(\omega)$ is the causal, passive interband/core permittivity (for Au, the 6-oscillator representation of Decca et al. (2007) fitted to Palik (1985); for Cu at $12\text{--}50\,\mathrm{Hz}$, $|\varepsilon_b - 1| \lesssim 10 \ll |\sigma_0/(\varepsilon_0\omega)| \sim 10^{16}$).

### 2.1 Semiclassical Boltzmann–Chambers Kinetic Theory (Reuter–Sondheimer / Kliewer–Fuchs / Mermin)

Consider conduction electrons of effective mass $m$, charge $-e$, Fermi velocity $v_F$, plasma frequency $\omega_p = \sqrt{n e^2 / (\varepsilon_0 m)}$, and momentum relaxation rate $\gamma = v_F / \ell$ (mean free path $\ell$). Linearizing the Boltzmann transport equation for the distribution perturbation $\delta f(\mathbf{r}, \mathbf{v}, t) = f - f_0(\mathcal{E})$ in the particle-conserving relaxation-time approximation (local equilibrium shift $\delta\mu(\mathbf{r}, t)$ to preserve $\partial_t \rho + \nabla\cdot\mathbf{J} = 0$, equivalent to the semiclassical limit of Mermin (1970)):
$$
\left(\frac{\partial}{\partial t} + \mathbf{v}\cdot\nabla + \gamma\right)\delta f = \left(e\mathbf{v}\cdot\mathbf{E} + \gamma \delta\mu\right)\left(-\frac{\partial f_0}{\partial \mathcal{E}}\right).
$$
For a **transverse** wave ($\mathbf{q}\cdot\mathbf{E}_T = 0$), charge density vanishes identically ($\delta\mu \equiv 0$). Fourier transforming with $e^{i(\mathbf{q}\cdot\mathbf{r} - \omega t)}$ gives
$$
\delta f_T(\mathbf{v}) = \frac{e\,\mathbf{v}\cdot\mathbf{E}_T}{-i(\omega - \mathbf{q}\cdot\mathbf{v} + i\gamma)}\left(-\frac{\partial f_0}{\partial \mathcal{E}}\right).
$$
Integrating $\mathbf{J}_T = -e \int \frac{2\, d^3 p}{(2\pi\hbar)^3}\, \mathbf{v}\, \delta f_T(\mathbf{v})$ over the spherical Fermi surface ($u = \cos\theta = \hat{\mathbf{q}}\cdot\hat{\mathbf{v}} \in [-1, 1]$) with transverse angular weight $\frac{3}{4}(1 - u^2)$ yields the exact Reuter–Sondheimer / Boltzmann–Chambers transverse conductivity and permittivity:
$$
\sigma_T^{\mathrm{BC}}(\omega, q) = \frac{3 i \varepsilon_0 \omega_p^2}{4} \int_{-1}^{1} \frac{(1 - u^2)\, du}{\omega + i\gamma - q v_F u} = \frac{i \varepsilon_0 \omega_p^2}{\omega + i\gamma}\, g_T(s), \qquad s \equiv \frac{q v_F}{\omega + i\gamma},
\tag{2.1}
$$
$$
\boxed{\varepsilon_T^{\mathrm{BC}}(\omega, q) = \varepsilon_b(\omega) - \frac{\omega_p^2}{\omega(\omega + i\gamma)}\, g_T\!\left(\frac{q v_F}{\omega + i\gamma}\right), \qquad g_T(s) = \frac{3}{2 s^3}\left[(s^2 - 1)\operatorname{artanh}(s) + s\right],}
\tag{2.2}
$$
where $\operatorname{artanh}(s) = \frac{1}{2}\ln\frac{1+s}{1-s}$ takes its principal branch (analytic on $\mathbb{C} \setminus ((-\infty, -1]\cup [1, \infty))$). Using the Taylor expansion $g_T(s) = \sum_{n=0}^{\infty} \frac{3}{(2n+1)(2n+3)} s^{2n} = 1 + \frac{1}{5}s^2 + \frac{3}{35}s^4 + \cdots$ for $|s| \ll 1$, Eq. (2.2) recovers the exact local Drude permittivity at $q = 0$ and the leading hydrodynamic nonlocal correction $+\frac{1}{5}(q v_F)^2 / (\omega+i\gamma)^2$.

For a **longitudinal** wave ($\mathbf{E}_L \parallel \mathbf{q}$), enforcing charge conservation $\int \delta f\, d^3p = \int \delta\mu (-\partial f_0/\partial \mathcal{E})\, d^3p$ yields the exact particle-conserving Boltzmann–Mermin longitudinal permittivity (Kliewer & Fuchs 1968; Ford & Weber 1984):
$$
\varepsilon_L^{\mathrm{BC}}(\omega, q) = \varepsilon_b(\omega) + \frac{3\omega_p^2}{(q v_F)^2}\, \frac{1 - \frac{\operatorname{artanh}(s)}{s}}{1 - \frac{i\gamma}{\omega + i\gamma}\,\frac{\operatorname{artanh}(s)}{s}}, \qquad s = \frac{q v_F}{\omega + i\gamma}.
\tag{2.3}
$$
As $\omega \to 0$ at fixed $q > 0$, $\varepsilon_L^{\mathrm{BC}}(0, q) = \varepsilon_b(0) + \frac{k_{\mathrm{TF}}^2}{q^2}$ with $k_{\mathrm{TF}} = \sqrt{3}\omega_p/v_F$, reproducing exact static Thomas–Fermi screening.

On the imaginary Matsubara frequency axis $\omega = i\xi$ ($\xi > 0$), setting $v = \frac{q v_F}{\xi + \gamma} \in [0, \infty)$ gives $s = -i v$, $\operatorname{artanh}(-i v) = -i\arctan(v)$, so both functions are strictly real and positive:
$$
\varepsilon_T^{\mathrm{BC}}(i\xi, q) = \varepsilon_b(i\xi) + \frac{\omega_p^2}{\xi(\xi + \gamma)}\, f_T(v), \qquad f_T(v) = \frac{3}{2 v^3}\left[(1 + v^2)\arctan(v) - v\right] \in (0, 1],
\tag{2.4a}
$$
$$
\varepsilon_L^{\mathrm{BC}}(i\xi, q) = \varepsilon_b(i\xi) + \frac{\omega_p^2}{\xi(\xi + \gamma)}\, f_L(v; \xi, \gamma), \qquad f_L(v; \xi, \gamma) = \frac{3(\xi + \gamma)\xi}{v^2(\xi + \gamma)^2}\, \frac{v - \arctan(v)}{v - \frac{\gamma}{\xi+\gamma}\arctan(v)} > 0.
\tag{2.4b}
$$
Notice that $f_T(v)$ is strictly decreasing from $f_T(0) = 1$ to $f_T(v) \sim \frac{3\pi}{4 v}$ as $v \to \infty$ (the anomalous skin-effect Landau damping regime).

#### Analyticity, Passivity, Kramers–Kronig, and $f$-Sum Rule Proofs for $\varepsilon_T^{\mathrm{BC}}$

1. **Causality (Upper-Half-Plane Analyticity):** In the integral representation (2.1), the denominator $\omega + i\gamma - q v_F u$ vanishes only on the horizontal branch cut $\operatorname{Im}\omega = -\gamma < 0$, $\operatorname{Re}\omega \in [-q v_F, +q v_F]$ strictly in the lower half-plane. Thus $\omega[\varepsilon_T^{\mathrm{BC}}(\omega, q) - \varepsilon_b(\omega)]$ is holomorphic throughout $\operatorname{Im}\omega \ge 0$, with only a simple conductivity pole $i\sigma_T^{\mathrm{BC}}(0, q)/(\varepsilon_0\omega)$ at $\omega = 0$.
2. **Onsager Reality Symmetry:** Taking the complex conjugate of (2.1) and changing $u \to -u$ immediately gives $\varepsilon_T^{\mathrm{BC}}(-\omega^*, q) = [\varepsilon_T^{\mathrm{BC}}(\omega, q)]^*$ (verified to $2.23 \times 10^{-16}$ in Suite 1).
3. **Strict Passivity:** Taking the imaginary part of (2.1) for real $\omega > 0$ yields a manifestly positive integrand:
   $$
   \operatorname{Im}\varepsilon_T^{\mathrm{BC}}(\omega, q) = \operatorname{Im}\varepsilon_b(\omega) + \frac{3\omega_p^2 \gamma}{4\omega} \int_{-1}^{1} \frac{(1 - u^2)\, du}{(\omega - q v_F u)^2 + \gamma^2} > 0 \qquad \forall \omega > 0,\ q \ge 0.
   \tag{2.5}
   $$
   Suite 1 verifies $\min \operatorname{Im}\varepsilon_T^{\mathrm{BC}} = 2.421 \times 10^{-3} > 0$ across 15 decades of $\omega \in [10, 10^{16}]\,\mathrm{rad/s}$ and 9 decades of $q \in [10, 10^{10}]\,\mathrm{m}^{-1}$.
4. **Kramers–Kronig Dispersion & Exact $f$-Sum Rule:** By Cauchy's theorem applied to $[\varepsilon_T^{\mathrm{BC}}(\omega, q) - 1] = \mathcal{O}(\omega^{-2})$ in $\operatorname{Im}\omega > 0$,
   $$
   \varepsilon_T^{\mathrm{BC}}(i\xi, q) - 1 = \frac{2}{\pi} \int_0^\infty \frac{\omega \operatorname{Im}\varepsilon_T^{\mathrm{BC}}(\omega, q)}{\omega^2 + \xi^2}\, d\omega, \qquad \frac{2}{\pi}\int_0^\infty \omega \operatorname{Im}\left[\varepsilon_T^{\mathrm{BC}}(\omega, q) - 1\right]\, d\omega = \omega_p^2 \quad \forall q \ge 0, \gamma > 0.
   \tag{2.6}
   $$
   (Setting $\varepsilon_b = 1$, exchanging the $\omega$- and $u$-integrals in (2.5) gives $\frac{2}{\pi}\int_0^\infty \frac{\gamma\,d\omega}{(\omega - q v_F u)^2 + \gamma^2} + \frac{2}{\pi}\int_0^\infty \frac{\gamma\,d\omega}{(\omega + q v_F u)^2 + \gamma^2} = \frac{2}{\pi}\int_{-\infty}^\infty \frac{\gamma\,d\omega}{\omega^2 + \gamma^2} = 2$, and $\frac{3}{4}\int_{-1}^1 (1 - u^2)\, du = 1$, proving the $f$-sum rule identically for every $q$ and $\gamma$.) Suite 1 verifies both identities to $9.70 \times 10^{-15}$ (KK) and $5.74 \times 10^{-15}$ ($f$-sum rule).

### 2.2 Gauge-Invariant Quantum Lindhard–Mermin Response (Kliewer–Fuchs 1969) & Landau Diamagnetism

At the quantum random-phase-approximation (RPA) level with gauge-invariant relaxation-time broadening (Kliewer & Fuchs 1969, Phys. Rev. **181**, 552; **185**, 905; Mermin 1970), the transverse current–current polarization function of a degenerate free Fermi gas of Fermi wave vector $k_F = m v_F / \hbar$ satisfies the exact Lehmann / electron-hole spectral representation:
$$
\varepsilon_T^{\mathrm{KF}}(\omega, q) = \varepsilon_b(\omega) - \frac{\omega_p^2}{\omega^2}\, \tilde{\Pi}_T(0, q) + \omega_p^2 \frac{\omega + i\gamma}{\omega} \int_0^\infty \frac{2\,\rho_T(\nu, q)}{\nu\left[\nu^2 - (\omega + i\gamma)^2\right]}\, d\nu,
\tag{2.7}
$$
where the dimensionless electron-hole spectral density $\rho_T(\nu, q) \ge 0$ is supported strictly on the exact Pauli-allowed continuum $\nu \in [0, (1+z)q v_F]$, with $z \equiv q / (2 k_F)$ and $a \equiv \nu / (q v_F)$. Evaluating the exact Fermi-sphere angular integral $\int_{|\mathbf{k}| \le k_F < |\mathbf{k}+\mathbf{q}|} k_\perp^2 \delta(\hbar\nu - \mathcal{E}_{\mathbf{k}+\mathbf{q}} + \mathcal{E}_{\mathbf{k}})\, d^3k$ with $k_\parallel = k_F(a - z)$ over $k_\perp^2 \in [k_{\perp,\min}^2, k_F^2 - k_\parallel^2]$ yields the exact piecewise polynomial spectral density:
* **Region I** ($z < 1$, $0 \le a \le 1 - z$, where $|\mathbf{k}+\mathbf{q}| > k_F$ sets $k_{\perp,\min}^2 = k_F^2 - (k_\parallel + q)^2 = k_F^2[1 - (a+z)^2]$):
  $$
  \int_{k_{\perp,\min}^2}^{k_F^2 - k_\parallel^2} k_\perp^2\, d(k_\perp^2) = \frac{k_F^4}{2}\left[\big(1 - (a-z)^2\big)^2 - \big(1 - (a+z)^2\big)^2\right] = 4 z a (1 - a^2 - z^2) k_F^4,
  $$
  giving
  $$
  \rho_T(\nu, q) = \frac{3 a}{4 q v_F}\left(1 - a^2 - z^2\right) \qquad (z < 1,\ 0 \le a \le 1 - z).
  \tag{2.8a}
  $$
* **Region II** ($|1 - z| \le a \le 1 + z$, where $k_{\perp,\min}^2 = 0$):
  $$
  \int_0^{k_F^2 - k_\parallel^2} k_\perp^2\, d(k_\perp^2) = \frac{k_F^4}{2}\left[1 - (a - z)^2\right]^2,
  $$
  giving
  $$
  \rho_T(\nu, q) = \frac{3}{32 z q v_F}\left[1 - (a - z)^2\right]^2 \qquad (|1 - z| \le a \le 1 + z),
  \tag{2.8b}
  $$
and $\rho_T(\nu, q) \equiv 0$ outside $[0, (1+z) q v_F]$. In the classical limit $z = q/(2 k_F) \to 0$, Region II shrinks to measure zero while Region I becomes $\rho_T(\nu, q) \to \frac{3 a (1 - a^2)}{4 q v_F}$ on $a \in [0, 1]$, recovering $\varepsilon_T^{\mathrm{BC}}(\omega, q)$ identically!

The spectral representation (2.7)–(2.8) delivers three exact structural theorems simultaneously:
1. **Exact Analytic Strict Passivity (and Zero Numerical Cancellation):** Taking the imaginary part of (2.7) for real $\omega > 0$ gives
   $$
   \operatorname{Im}\left[\frac{\omega + i\gamma}{\omega(\nu^2 - (\omega + i\gamma)^2)}\right] = \frac{\gamma(\nu^2 + \omega^2 + \gamma^2)}{\omega\left[(\nu^2 - \omega^2 + \gamma^2)^2 + 4\omega^2\gamma^2\right]} > 0 \qquad \forall \nu > 0,\ \omega > 0,\ \gamma > 0.
   \tag{2.9}
   $$
   Because $\rho_T(\nu, q) \ge 0$, $\operatorname{Im}\varepsilon_T^{\mathrm{KF}}(\omega, q) > 0$ holds unconditionally for all $\omega > 0, q \ge 0$ (verified to $\min \operatorname{Im}\varepsilon_T^{\mathrm{KF}} = 2.421 \times 10^{-3} > 0$ and Onsager symmetry $9.61 \times 10^{-17}$ in Suite 1).
2. **Exact Diamagnetic Residue & Static Landau Orbital Diamagnetism:** Integrating $\int_0^\infty \frac{2\rho_T(\nu, q)}{\nu}\, d\nu$ explicitly via the exact $f$-sum rule gives the static residual diamagnetic function
   $$
   \tilde{\Pi}_T(0, q) \equiv 1 - \int_0^\infty \frac{2\rho_T(\nu, q)}{\nu}\, d\nu = \frac{3}{8}\left(1 + z^2\right) - \frac{3(1 - z^2)^2}{16 z}\ln\left|\frac{1 + z}{1 - z}\right| = z^2 - \frac{1}{5}z^4 + \mathcal{O}(z^6) \qquad (z \ll 1).
   \tag{2.10}
   $$
   At low frequency $\omega \to 0$ and small $q \ll 2 k_F$, the **sole** $1/\omega^2$ double pole of the exact quantum electron gas is therefore
   $$
   \varepsilon_T^{\mathrm{KF}}(\omega, q)\Big|_{\text{double pole}} = -\frac{\omega_p^2 z^2}{\omega^2} = -\frac{c^2 q^2}{\omega^2}\left(\frac{\omega_p^2}{4 k_F^2 c^2}\right) = +\frac{c^2 q^2}{\omega^2}\,\chi_L,
   \tag{2.11}
   $$
   identifying the exact **Landau orbital diamagnetic susceptibility** (independent of $\gamma$):
   $$
   \chi_L = -\frac{\omega_p^2}{4 k_F^2 c^2} = -\frac{\mu_0 e^2 k_F}{12\pi^2 m}.
   \tag{2.12}
   $$
   Evaluating (2.12) gives $\chi_L(\mathrm{Cu}) = -1.8972 \times 10^{-6}$ (verified numerically from the $\xi \to 0$ limit of (2.7) to relative error $2.72 \times 10^{-6}$) and $\chi_L(\mathrm{Au}) = -3.5561 \times 10^{-6}$.
3. **Zero-Matsubara TE Reflection Amplitude:** Substituting $\varepsilon_T^{\mathrm{KF}}(i\xi, k) \simeq \frac{c^2 k^2}{\xi^2}(-\chi_L)$ into the specular surface impedance yields $\mu_{\mathrm{eff}}(0) = 1 + \chi_L$ and
   $$
   r_{\mathrm{TE}}^{\mathrm{KF}}(0, k_\parallel) = \frac{\mu_{\mathrm{eff}}(0) - 1}{\mu_{\mathrm{eff}}(0) + 1} = \frac{\chi_L}{2 + \chi_L} \approx \begin{cases} -9.49 \times 10^{-7} & (\mathrm{Cu}), \\ -1.78 \times 10^{-6} & (\mathrm{Au}). \end{cases}
   \tag{2.13}
   $$
   Because the Lifshitz integrand depends on $r_{\mathrm{TE}}^2 \sim 3 \times 10^{-12}$, quantum Landau diamagnetism cannot generate the $\mathcal{O}(1)$ static TE reflection required by the plasma model.

---

## 3. Surface Boundary Prescriptions & TE/TM Reflection Amplitudes

Translational invariance normal to the metal boundary ($z = 0$) is broken by the interface, so bulk $\varepsilon_{T, L}(\omega, \mathbf{k})$ must be paired with an electron-scattering boundary condition at $z = 0$ (and $z = -D$ for a finite slab). We derive all three standard microscopic prescriptions.

### 3.1 Specular Reflection Half-Space ($p_{\mathrm{spec}} = 1$, Kliewer–Fuchs 1968)

For specular electron reflection at $z = 0$, the distribution perturbation satisfies $\delta f(z=0^-, v_z) = \delta f(z=0^-, -v_z)$, allowing exact symmetric continuation of the transverse electric field $E_y(z) = E_y(-z)$ to all $z \in (-\infty, \infty)$ with a surface sheet current $2 H_x(0^-) \delta(z)$ driven by the jump in $\partial_z E_y$ across $z = 0$. Taking the 1D Fourier transform in $z$:
$$
\left[k_\parallel^2 + k_z^2 - \varepsilon_T(\omega, k)\frac{\omega^2}{c^2}\right] \tilde{E}_y(k_z) = -2 i\omega\mu_0 H_x(0^-), \qquad k = \sqrt{k_\parallel^2 + k_z^2}.
$$
Inverting at $z = 0^-$ yields the exact specular TE surface impedance $Z_s^{\mathrm{spec}} \equiv E_y(0^-) / H_x(0^-)$ and reflection amplitude $R_s^{\mathrm{spec}}$ (continuity of $E_y$ and $H_x = \frac{1}{i\omega\mu_0}\partial_z E_y$ at $z = 0$):
$$
Z_s^{\mathrm{spec}}(\omega, k_\parallel) = \frac{-i\omega\mu_0}{\pi} \int_{-\infty}^{\infty} \frac{dk_z}{k_\parallel^2 + k_z^2 - \varepsilon_T(\omega, k)\frac{\omega^2}{c^2}}, \qquad R_s^{\mathrm{spec}}(\omega, k_\parallel) = \frac{q Z_s^{\mathrm{spec}} + i\omega\mu_0}{q Z_s^{\mathrm{spec}} - i\omega\mu_0}.
\tag{3.1}
$$
On the imaginary frequency axis $\omega = i\xi_l$, defining the dimensionless impedance $\zeta_{\mathrm{TE}} = -\frac{i}{c\mu_0} Z_s$ (matching Eq. (6) of Klimchitskaya & Mostepanenko (2022) and Esquivel & Svetovoy (2004)), the specular TE and TM reflection coefficients entering the Lifshitz formula are
$$
\zeta_{\mathrm{TE}}^{\mathrm{spec}}(i\xi_l, k_\parallel) = \frac{2\xi_l}{\pi c} \int_0^\infty \frac{dk_z}{k^2 + \varepsilon_T(i\xi_l, k)\frac{\xi_l^2}{c^2}}, \qquad r_{\mathrm{TE}}^{\mathrm{spec}}(i\xi_l, k_\parallel) = \frac{c q_l \zeta_{\mathrm{TE}}^{\mathrm{spec}} - \xi_l}{c q_l \zeta_{\mathrm{TE}}^{\mathrm{spec}} + \xi_l},
\tag{3.2a}
$$
$$
\zeta_{\mathrm{TM}}^{\mathrm{spec}}(i\xi_l, k_\parallel) = \frac{2\xi_l}{\pi c} \int_0^\infty \frac{dk_z}{k^2}\left[\frac{k_\parallel^2}{\varepsilon_L(i\xi_l, k)\frac{\xi_l^2}{c^2}} + \frac{k_z^2}{k^2 + \varepsilon_T(i\xi_l, k)\frac{\xi_l^2}{c^2}}\right], \qquad r_{\mathrm{TM}}^{\mathrm{spec}}(i\xi_l, k_\parallel) = \frac{c q_l - \xi_l \zeta_{\mathrm{TM}}^{\mathrm{spec}}}{c q_l + \xi_l \zeta_{\mathrm{TM}}^{\mathrm{spec}}}.
\tag{3.2b}
$$
In the local limit $\varepsilon_{T, L} \to \varepsilon(\omega)$, contour integration of (3.1) yields $Z_s = \frac{-i\omega\mu_0}{p}$ with $p = \sqrt{k_\parallel^2 - \varepsilon\omega^2/c^2}$ ($\operatorname{Re} p > 0$), giving the exact Fresnel formula $R_s = \frac{q - p}{q + p}$ (verified to $1.14 \times 10^{-16}$ in Suite 2).

### 3.2 Specular Reflection Finite-Thickness Slab ($z \in [-D, 0]$)

Because copper's skin depth at $12\,\mathrm{Hz}$ ($\delta = 19.15\,\mathrm{mm}$) is comparable to the plate thickness $D = 2.5\,\mathrm{cm}$, finite-thickness reflections from the back face $z = -D$ are essential ($R_s$ differs from the half-space by $\sim 5\%$ at $12\,\mathrm{Hz}$). With specular electron reflection at both faces $z = 0$ and $z = -D$, the field $E_y(z)$ extends periodically with period $2D$ as an even cosine Fourier series in discrete normal wave numbers $k_n = \frac{n\pi}{D}$ ($n = 0, 1, 2, \dots$). Decomposing an arbitrary excitation into **even** ($H_x(-D^+) = -H_x(0^-)$) and **odd** ($H_x(-D^+) = +H_x(0^-)$) slab modes yields the exact nonlocal surface impedances:
$$
Z_{\mathrm{even}}(\omega, k_\parallel; D) = \frac{-2 i\omega\mu_0}{D} \sum_{m=0}^{\infty}{\vphantom{\sum}}' \frac{1}{k_\parallel^2 + \left(\frac{2 m \pi}{D}\right)^2 - \varepsilon_T\!\left(\omega, \sqrt{k_\parallel^2 + (2m\pi/D)^2}\right)\frac{\omega^2}{c^2}},
\tag{3.3a}
$$
$$
Z_{\mathrm{odd}}(\omega, k_\parallel; D) = \frac{-2 i\omega\mu_0}{D} \sum_{m=0}^{\infty} \frac{1}{k_\parallel^2 + \left(\frac{(2 m + 1)\pi}{D}\right)^2 - \varepsilon_T\!\left(\omega, \sqrt{k_\parallel^2 + ((2m+1)\pi/D)^2}\right)\frac{\omega^2}{c^2}},
\tag{3.3b}
$$
where the prime halves the $m = 0$ term. Matching both vacuum interfaces ($z = 0$ and $z = -D$) gives the exact finite-slab TE reflection amplitude:
$$
\boxed{R_s^{\mathrm{spec}}(\omega, k_\parallel; D) = \frac{1}{2}\left(r_{\mathrm{even}} + r_{\mathrm{odd}}\right), \qquad r_{\mathrm{even/odd}} = \frac{q Z_{\mathrm{even/odd}} + i\omega\mu_0}{q Z_{\mathrm{even/odd}} - i\omega\mu_0}.}
\tag{3.4}
$$
In the local limit, the exact partial-fraction identities $\frac{2}{D}\sum_{m=0}^{\infty}{}' \frac{1}{p^2 + (2m\pi/D)^2} = \frac{\coth(pD/2)}{2p}$ and $\frac{2}{D}\sum_{m=0}^{\infty}\frac{1}{p^2 + ((2m+1)\pi/D)^2} = \frac{\tanh(pD/2)}{2p}$ reduce (3.4) identically to the standard multilayer Fresnel slab formula
$$
R_s^{\mathrm{loc}}(\omega, k_\parallel; D) = \frac{q^2 - p^2}{q^2 + p^2 + 2 q p \coth(p D)} = \frac{r_{01}(1 - e^{-2 p D})}{1 - r_{01}^2 e^{-2 p D}}, \qquad r_{01} = \frac{q - p}{q + p}
\tag{3.5}
$$
(verified to exact machine precision `0.00e+00` in Suite 2).

### 3.3 Diffuse Electron Scattering Half-Space ($p_{\mathrm{spec}} = 0$, Wiener–Hopf Factorization)

For completely diffuse scattering at $z = 0$ ($\delta f(z=0^-, v_z < 0) = 0$), the half-space integro-differential equation $\left(\partial_z^2 - k_\parallel^2 + \frac{\omega^2}{c^2}\right) E_y(z) = -\frac{i\omega\mu_0}{2\pi}\int_{-\infty}^{0} K_T(z - z') E_y(z')\, dz'$ ($z < 0$) is a Wiener–Hopf equation with symbol $D_T(k_z) = k_\parallel^2 + k_z^2 - \varepsilon_T(\omega, k)\frac{\omega^2}{c^2}$. Factoring $D_T(k_z) / (k_z^2 + p_0^2) = \tau_+(k_z) \tau_-(k_z)$ into analytic zero-free factors in the upper and lower $k_z$-half-planes (Reuter & Sondheimer 1948; Kliewer & Fuchs 1970, Phys. Rev. B **2**, 2923) yields the exact closed-form diffuse surface impedance:
$$
\frac{1}{Z_s^{\mathrm{diff}}(\omega, k_\parallel)} = \frac{i}{\pi\omega\mu_0} \int_0^\infty \ln\!\left(\frac{k_\parallel^2 + k_z^2 - \varepsilon_T(\omega, k)\frac{\omega^2}{c^2}}{k_z^2}\right) dk_z = \frac{i}{\omega\mu_0}\left[p_0 + \frac{1}{\pi}\int_0^\infty \ln\!\left(1 - \frac{[\varepsilon_T(\omega, k) - \varepsilon_0]\frac{\omega^2}{c^2}}{k_z^2 + p_0^2}\right) dk_z\right],
\tag{3.6}
$$
where $p_0 = \sqrt{k_\parallel^2 - \varepsilon_0\omega^2/c^2}$ ($\operatorname{Re} p_0 > 0$) with $\varepsilon_0 = \varepsilon_T(\omega, 0)$ extracts the exact local contribution analytically and leaves an exponentially fast, cancellation-free nonlocal integral. Suite 2 verifies two rigorous benchmarks of (3.6):
1. **Exact local limit:** $\varepsilon_T = \varepsilon_0 \implies Z_s^{\mathrm{diff}} = -i\omega\mu_0 / p_0$, matching Fresnel to `0.00e+00`.
2. **Exact Reuter–Sondheimer (1948) extreme anomalous skin-effect ratio:** With the asymptotic kernel $\varepsilon_T \to 1 + i\frac{3\pi}{4}\frac{\omega_p^2}{\omega k v_F}$, numerical evaluation of (3.1) and (3.6) yields
   $$
   \frac{Z_s^{\mathrm{diff}}}{Z_s^{\mathrm{spec}}} = 1.125000000000 + 3.97 \times 10^{-15} i \quad \left(\text{exact: } \frac{9}{8} = 1.125\right).
   $$
Notice a crucial physical difference from specular scattering: whereas specular reflection has zero linear $\mathcal{O}(\ell/\delta)$ shift (because $\varepsilon_T(\omega, k)$ is even in $k$), diffuse scattering breaks bulk parity at $z = 0$ and introduces a genuine $\mathcal{O}(\ell/\delta)$ surface-scattering correction—making it the largest first-principles nonlocal effect in both regimes!

---

## 4. Exact Passivity, Quarter-Disk Confinement & Obstruction Theorems

Before fitting any specific model to Dhital et al.'s data, we prove four model-independent theorems governing **all** causal passive linear planar media.

### Theorem 1 (Universal Evanescent TE Passivity)

> **Statement.** Let any linear, time-invariant, planarly translation-invariant, passive medium occupy $z \le 0$ (local or spatially nonlocal, isotropic or anisotropic, magnetic or nonmagnetic, homogeneous or arbitrarily stratified, finite thickness or semi-infinite, under any passive electron boundary prescription). Then in the $\exp(-i\omega t)$ convention, for every real frequency $\omega > 0$ and every real evanescent wave number $k_\parallel > \omega/c$, the TE reflection amplitude $R_s(\omega, k_\parallel)$ satisfies
> $$
> \boxed{\operatorname{Im} R_s(\omega, k_\parallel) \ge 0.}
> \tag{4.1}
> $$

**Proof.** Excite the interface $z = 0^+$ with a single evanescent s-polarized mode of wave vector $\mathbf{k}_\parallel = k_\parallel \hat{\mathbf{x}}$ ($k_\parallel > \omega/c$, $q = \sqrt{k_\parallel^2 - \omega^2/c^2} > 0$) and electric field
$$
\mathbf{E}(\mathbf{r}, \omega) = E_0 \hat{\mathbf{y}}\, e^{i k_\parallel x}\left(e^{q z} + R_s(\omega, k_\parallel) e^{-q z}\right) \qquad (z > 0).
$$
From $\mathbf{H} = \frac{1}{i\omega\mu_0}\nabla\times\mathbf{E}$, the tangential magnetic field at $z = 0^+$ is
$$
H_x(x, 0^+) = -\frac{1}{i\omega\mu_0}\frac{\partial E_y}{\partial z}\bigg|_{z=0^+} = \frac{i q}{\omega\mu_0} E_0\, e^{i k_\parallel x}\left(1 - R_s\right).
$$
The time-averaged electromagnetic power flux entering the medium across $z = 0$ (in the $-\hat{\mathbf{z}}$ direction) per unit area is
$$
P_{\mathrm{abs}}(\omega, k_\parallel) = -\frac{1}{2}\operatorname{Re}\left(\mathbf{E} \times \mathbf{H}^*\right)\cdot\hat{\mathbf{z}}\Big|_{z=0^+} = \frac{1}{2}\operatorname{Re}\left(E_y H_x^*\right)\Big|_{z=0^+}.
$$
Substituting $E_y(0^+) = E_0(1 + R_s)$ and $H_x^*(0^+) = -\frac{i q}{\omega\mu_0} E_0^*(1 - R_s^*)$ yields the exact identity
$$
P_{\mathrm{abs}}(\omega, k_\parallel) = \frac{q |E_0|^2}{2\omega\mu_0}\operatorname{Re}\!\left[-i(1 + R_s)(1 - R_s^*)\right] = \frac{q |E_0|^2}{2\omega\mu_0}\operatorname{Re}\!\left[-i(1 - |R_s|^2) - 2i\cdot i\operatorname{Im} R_s\right] = \frac{q |E_0|^2}{\omega\mu_0}\,\operatorname{Im} R_s(\omega, k_\parallel).
\tag{4.2}
$$
By passivity (the second law of thermodynamics: a passive medium cannot emit net steady-state monochromatic electromagnetic energy into vacuum when driven by an external evanescent source), $P_{\mathrm{abs}}(\omega, k_\parallel) \ge 0$ for all $\omega > 0$ and $k_\parallel > \omega/c$. Since $q, \omega, \mu_0 > 0$, Eq. (4.2) implies $\operatorname{Im} R_s(\omega, k_\parallel) \ge 0$. $\blacksquare$

*(Verified to $2.03 \times 10^{-16}$ in Suite 2.)*

**Scope of the Gralak et al. (2015) Citation in Dhital et al. (2026):** Dhital et al. (2026) cite Gralak, Lequime, Zerrad, & Amra (2015) [J. Opt. Soc. Am. A **32**, 456, arXiv:1401.0461] to argue that causality and passivity impose no constraints on the phase of reflection coefficients for evanescent waves. Direct inspection of Gralak et al. (2015) proves the opposite: Gralak et al.'s Result 1 explicitly proves holomorphicity of $R(\omega, k_\parallel)$ in the upper half $\omega$-plane for **every fixed real $k_\parallel$**, including evanescent modes $c k_\parallel > \omega$. Their caveat about evanescent waves applies solely to analytic continuation along a fixed complex angle $\boldsymbol{\kappa} = z\mathbf{u}$ with $c|\mathbf{u}| > 1$ (where $|R|$ need not be $\le 1$ on the real axis, so Blaschke zeros can occur). For fixed real $k_\parallel > \omega/c$, Theorem 1's sign constraint $\operatorname{Im} R_s(\omega, k_\parallel) \ge 0$ holds **without exception**, even when evanescent amplification $|R_s| > 1$ occurs (e.g., via magnetic surface polaritons).

---

### Theorem 2 (Quarter-Disk Confinement $\mathcal{Q}_2$ & Exact Nonmagnetic Supremum on $\operatorname{Im} B_x^{(r)}$)

> **Statement.** Let $\varepsilon_T(\omega, k)$ be any passive nonmagnetic transverse permittivity satisfying $\operatorname{Im}\varepsilon_T(\omega, k) \ge 0$ and $\operatorname{Re}\varepsilon_T(\omega, k) \le 1$ for all $k \ge k_\parallel$ at fixed $\omega > 0$ (satisfied by Drude, Boltzmann–Chambers, hydrodynamic, and quantum Lindhard–Mermin models across the entire metallic regime below interband onset). Then for every $k_\parallel > \omega/c$, under (a) specular half-space (3.1), (b) specular finite slab of **any** thickness $D > 0$ (3.4), or (c) diffuse Wiener–Hopf half-space (3.6):
> $$
> \boxed{\operatorname{Re} R_s(\omega, k_\parallel) \le 0, \qquad 0 \le \operatorname{Im} R_s(\omega, k_\parallel) \le 1, \qquad |R_s(\omega, k_\parallel)| \le 1,}
> \tag{4.3}
> $$
> i.e., $R_s(\omega, k_\parallel)$ is confined to the closed second-quadrant quarter-disk $\mathcal{Q}_2$. Consequently, for every geometry $(h, x)$ and every frequency $\omega_d > 0$,
> $$
> \boxed{\operatorname{Im} B_x^{(r)}(\omega_d; x, h) \le \mathcal{U}(x, h) \equiv \frac{\mu_0 m_0^e}{4\pi} \int_{k_d}^\infty k_\parallel^2 \left[-J_1(k_\parallel x)\right]_+ e^{-2 h \sqrt{k_\parallel^2 - k_d^2}}\, dk_\parallel,}
> \tag{4.4}
> $$
> where $[u]_+ = \max(u, 0)$ selects exclusively the negative lobes of $J_1(k_\parallel x)$ ($k_\parallel x \in [j_{1, 1}, j_{1, 2}] \cup [j_{1, 3}, j_{1, 4}] \cup \cdots$).

**Proof.** Let $D_T(k) \equiv k^2 - \varepsilon_T(\omega, k) k_d^2$ ($k_d = \omega/c$, $k = \sqrt{k_\parallel^2 + k_z^2} \ge k_\parallel > k_d$). Because $\operatorname{Re}\varepsilon_T \le 1$ and $\operatorname{Im}\varepsilon_T \ge 0$,
$$
\operatorname{Re} D_T(k) = k^2 - (\operatorname{Re}\varepsilon_T) k_d^2 \ge k^2 - k_d^2 = q^2 + k_z^2 > 0, \qquad \operatorname{Im} D_T(k) = -(\operatorname{Im}\varepsilon_T) k_d^2 \le 0.
$$
Thus $D_T(k)$ lies strictly in the fourth quadrant $\{\operatorname{Re} > 0, \operatorname{Im} \le 0\}$ with $\operatorname{Re} D_T(k) \ge q^2 + k_z^2$.

* **(a) Specular half-space:** Define the dimensionless admittance parameter $\alpha \equiv \frac{i q}{\omega\mu_0} Z_s^{\mathrm{spec}} = \frac{q}{\pi} \int_{-\infty}^{\infty} \frac{dk_z}{D_T(k)}$. Since $1/D_T(k)$ lies in the first quadrant and satisfies
  $$
  \operatorname{Re}\!\left(\frac{1}{D_T(k)}\right) = \frac{\operatorname{Re} D_T}{|D_T|^2} \le \frac{1}{\operatorname{Re} D_T} \le \frac{1}{q^2 + k_z^2},
  $$
  integrating over $k_z \in (-\infty, \infty)$ gives $\operatorname{Re}\alpha \in (0, 1]$ and $\operatorname{Im}\alpha \ge 0$, and moreover $|\alpha| \le \frac{q}{\pi}\int_{-\infty}^\infty \frac{dk_z}{|D_T(k)|} \le \frac{q}{\pi}\int_{-\infty}^\infty \frac{dk_z}{q^2 + k_z^2} = 1$. Since $R_s = \frac{\alpha - 1}{\alpha + 1}$:
  $$
  |R_s|^2 = \frac{(\operatorname{Re}\alpha - 1)^2 + (\operatorname{Im}\alpha)^2}{(\operatorname{Re}\alpha + 1)^2 + (\operatorname{Im}\alpha)^2} \le 1, \qquad \operatorname{Re} R_s = \frac{|\alpha|^2 - 1}{|\alpha + 1|^2} \le 0, \qquad \operatorname{Im} R_s = \frac{2\operatorname{Im}\alpha}{|\alpha + 1|^2} \ge 0,
  $$
  and $\operatorname{Im} R_s \le |R_s| \le 1$.
* **(b) Specular finite slab (any $D > 0$):** Let $C \equiv \coth(qD/2) > 1$, so $1/C = \tanh(qD/2) < 1$ and $(C-1)/(C+1) = e^{-qD}$. For each discrete normal wave number $k_n = n\pi/D$, the term $w_n \equiv 1/D_T(k_n)$ obeys $\operatorname{Re} D_T(k_n) \ge q^2 + k_n^2 > 0$ and $\operatorname{Im} D_T(k_n) \le 0$, hence $\operatorname{Re} w_n > 0$, $\operatorname{Im} w_n \ge 0$, and the exact Apollonian disk inequality $|w_n|^2 \le \frac{\operatorname{Re} w_n}{q^2 + k_n^2}$. Consequently both $\alpha_{\mathrm{even}} \equiv \frac{i q}{\omega\mu_0} Z_{\mathrm{even}} = \sum_{m=0}^\infty c_m w_{2m}$ ($c_0 = q/D$, $c_m = 2q/D$ for $m \ge 1$) and $\alpha_{\mathrm{odd}} \equiv \frac{i q}{\omega\mu_0} Z_{\mathrm{odd}} = \frac{2q}{D}\sum_{m=0}^\infty w_{2m+1}$ lie strictly in the first quadrant ($\operatorname{Re}\alpha_\nu > 0$, $\operatorname{Im}\alpha_\nu \ge 0$), implying $|r_\nu| < 1$ and $0 \le \operatorname{Im} r_\nu < 1$ for $\nu \in \{\mathrm{even}, \mathrm{odd}\}$. Hence their average $R_s = \frac{1}{2}(r_{\mathrm{even}} + r_{\mathrm{odd}}) = \frac{\alpha_{\mathrm{even}}\alpha_{\mathrm{odd}} - 1}{(\alpha_{\mathrm{even}}+1)(\alpha_{\mathrm{odd}}+1)}$ immediately satisfies $|R_s| < 1$ and $0 \le \operatorname{Im} R_s < 1$. Moreover, applying Cauchy–Schwarz with $\sum_{m=0}^\infty \frac{c_m}{q^2 + k_{2m}^2} = C$ yields
  $$
  |\alpha_{\mathrm{even}}|^2 \le \left(\sum_{m=0}^\infty \frac{c_m}{q^2 + k_{2m}^2}\right)\left(\sum_{m=0}^\infty c_m (q^2 + k_{2m}^2) |w_{2m}|^2\right) \le C \operatorname{Re}\alpha_{\mathrm{even}} \implies |\alpha_{\mathrm{even}}| \le C,
  $$
  and identically $|\alpha_{\mathrm{odd}}| \le 1/C < 1$. For $|\alpha_{\mathrm{even}}| \le 1$, $\operatorname{Re} r_{\mathrm{even}} \le 0 < e^{-qD}$; for $1 < |\alpha_{\mathrm{even}}| \le C$, substituting $\operatorname{Re}\alpha_{\mathrm{even}} \ge |\alpha_{\mathrm{even}}|^2 / C$ gives
  $$
  \operatorname{Re} r_{\mathrm{even}} = \frac{|\alpha_{\mathrm{even}}|^2 - 1}{|\alpha_{\mathrm{even}}|^2 + 2\operatorname{Re}\alpha_{\mathrm{even}} + 1} \le \frac{|\alpha_{\mathrm{even}}|^2 - 1}{(1 + 2/C)|\alpha_{\mathrm{even}}|^2 + 1} \le \frac{C^2 - 1}{C^2 + 2C + 1} = \frac{C - 1}{C + 1} = e^{-qD}.
  $$
  Meanwhile, since $|\alpha_{\mathrm{odd}}| \le 1/C < 1$ makes $|\alpha_{\mathrm{odd}}|^2 - 1 < 0$ and $\operatorname{Re}\alpha_{\mathrm{odd}} \le |\alpha_{\mathrm{odd}}|$,
  $$
  \operatorname{Re} r_{\mathrm{odd}} = \frac{|\alpha_{\mathrm{odd}}|^2 - 1}{|\alpha_{\mathrm{odd}}|^2 + 2\operatorname{Re}\alpha_{\mathrm{odd}} + 1} \le \frac{|\alpha_{\mathrm{odd}}|^2 - 1}{(|\alpha_{\mathrm{odd}}| + 1)^2} = \frac{|\alpha_{\mathrm{odd}}| - 1}{|\alpha_{\mathrm{odd}}| + 1} \le \frac{1/C - 1}{1/C + 1} = -e^{-qD}.
  $$
  Averaging yields $\operatorname{Re} R_s = \frac{1}{2}(\operatorname{Re} r_{\mathrm{even}} + \operatorname{Re} r_{\mathrm{odd}}) \le \frac{1}{2}(e^{-qD} - e^{-qD}) = 0$, proving $R_s^{\mathrm{spec}}(\omega, k_\parallel; D) \in \mathcal{Q}_2$ unconditionally for every $D > 0$.
* **(c) Diffuse Wiener–Hopf half-space:** In (3.6), let $w(k_z) \equiv \frac{D_T(k)}{k_z^2 + q^2}$. Then $\operatorname{Re} w(k_z) \ge 1$ and $\operatorname{Im} w(k_z) \le 0$, so $\ln w(k_z) = \ln|w| + i\arg w$ has $\operatorname{Re}\ln w \ge 0$ and $\arg w \in [-\frac{\pi}{2}, 0]$. Therefore
  $$
  \frac{1}{\alpha_{\mathrm{diff}}} \equiv \frac{\omega\mu_0}{i q Z_s^{\mathrm{diff}}} = 1 + \frac{1}{\pi q} \int_0^\infty \ln w(k_z)\, dk_z
  $$
  satisfies $\operatorname{Re}(1/\alpha_{\mathrm{diff}}) \ge 1$ and $\operatorname{Im}(1/\alpha_{\mathrm{diff}}) \le 0$, which implies $|\alpha_{\mathrm{diff}}| \le 1$, $\operatorname{Re}\alpha_{\mathrm{diff}} > 0$, $\operatorname{Im}\alpha_{\mathrm{diff}} \ge 0$, and hence $R_s^{\mathrm{diff}} = \frac{\alpha_{\mathrm{diff}} - 1}{\alpha_{\mathrm{diff}} + 1} \in \mathcal{Q}_2$.
* **Sharp Supremum on $\operatorname{Im} B_x^{(r)}$:** Taking the imaginary part of (1.1) and noting the overall minus sign,
  $$
  \operatorname{Im} B_x^{(r)}(\omega_d; x, h) = \frac{\mu_0 m_0^e}{4\pi} \int_0^\infty k_\parallel^2 \left[-J_1(k_\parallel x)\right] \operatorname{Im} R_s(\omega_d, k_\parallel)\, e^{-2 h \sqrt{k_\parallel^2 - k_d^2}}\, dk_\parallel.
  $$
  Because $0 \le \operatorname{Im} R_s \le 1$ on $k_\parallel > k_d$ (and the propagating interval $[0, k_d]$ has measure $\mathcal{O}(k_d^3) < 10^{-23}\,\mathrm{nT}$), pointwise maximization puts $\operatorname{Im} R_s = 1$ wherever $J_1(k_\parallel x) < 0$ and $\operatorname{Im} R_s = 0$ wherever $J_1(k_\parallel x) > 0$, yielding the exact supremum (4.4). $\blacksquare$

**Sign-Conditional Confrontation with Dhital et al. (2026) (Suite 5):** Because the dominant first lobe of $J_1(k_\parallel x)$ ($0 < k_\parallel x < 3.8317$) is strictly **positive**, the minus sign in (1.1) makes $\operatorname{Im} B_x^{(r)}$ strongly **negative** for every physical passive medium. Only the exponentially suppressed negative lobes ($k_\parallel \ge 3.8317 / x$) can contribute positively to $\operatorname{Im} B_x^{(r)}$, yielding small upper bounds $\mathcal{U}(x, h)$. **Conditional on taking Dhital et al.'s reported positive sign of $\operatorname{Im} B_x^{(r)}$ at face value** in the $\exp(-i\omega t)$ convention (see Section 5.3(a) for the phase-convention hypothesis), the reported measurements exceed $\mathcal{U}(x, h)$ by the ratios and $z$-scores below:

| Geometry $(h, x)$ [mm] | Exact Supremum $\mathcal{U}(x, h)$ [nT] | Reported $\operatorname{Im} B_x^{(r)}$ at $12\,\mathrm{Hz}$ [nT] | Violation Ratio ($12\,\mathrm{Hz}$) | Reported $\operatorname{Im} B_x^{(r)}$ at $50\,\mathrm{Hz}$ [nT] | Exclusion Significance ($50\,\mathrm{Hz}$) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $(42, 42)$ | $3.0200$ | $108.735 \pm 2.130$ | **$36.0\times$** | $84.521 \pm 0.201$ | **$405.5\sigma$** |
| $(42, 62)$ | $21.2532$ | $88.087 \pm 1.506$ | **$4.1\times$** | $60.161 \pm 0.182$ | **$213.8\sigma$** |
| $(50, 42)$ | $0.5088$ | $60.138 \pm 1.956$ | **$118.2\times$** | $46.007 \pm 0.171$ | **$266.1\sigma$** |
| $(50, 62)$ | $5.9961$ | $56.940 \pm 3.706$ | **$9.5\times$** | $38.719 \pm 0.166$ | **$197.1\sigma$** |
| $(62, 42)$ | $0.0376$ | $24.402 \pm 1.028$ | **$649.1\times$** | $19.951 \pm 0.162$ | **$122.9\sigma$** |
| $(62, 62)$ | $0.9388$ | $22.739 \pm 1.236$ | **$24.2\times$** | $19.160 \pm 0.156$ | **$116.8\sigma$** |

---

### Theorem 3 (Bounded-Amplification Convex LP Obstruction for Arbitrary Passive Media)

Could an exotic passive medium with magnetic response ($\mu \ne 1$) or resonant TE surface polaritons evade Theorem 2 by achieving evanescent amplification $\operatorname{Im} R_s(\omega_d, k_\parallel) > 1$ (while still obeying Theorem 1's universal passivity $\operatorname{Im} R_s \ge 0$)? **No.** Because Dhital et al. measure $\operatorname{Im} B_x^{(r)}$ simultaneously at **30 different $(h, x)$ points** at each frequency $f_d$, placing large positive weight $g(k_\parallel) \equiv \operatorname{Im} R_s(\omega_d, k_\parallel) \ge 0$ in the negative lobes of $J_1(k_\parallel x)$ at small $x$ necessarily injects an oscillating sign pattern at larger $x$ and decays far too rapidly with $h$ ($\sim e^{-2 h \cdot 3.83/x} \approx e^{-7.66 h/x}$) compared to the observed smooth positive profile!

> **Statement.** Fix any frequency $f_d \in \{12, 15, 20, 25, 50\}\,\mathrm{Hz}$ and any upper bound $M > 0$ on passive evanescent reflection: $0 \le g(k_\parallel) \equiv \operatorname{Im} R_s(\omega_d, k_\parallel) \le M$ for all $k_\parallel > k_d$. Let
> $$
> z_{\min}(f_d; M) \equiv \inf_{0 \le g \le M} \max_{1 \le j \le 30} \frac{\left|\operatorname{Im} B_x^{(r)}[g](h_j, x_j) - y_j^{(\mathrm{Im})}\right|}{\sigma_j^{(\mathrm{Im})}}
> \tag{4.5}
> $$
> be the minimax $z$-score over the 30 experimental $(h_j, x_j)$ observations at $f_d$. Splitting the integral at $K_{\mathrm{cut}} = 2000\,\mathrm{m}^{-1}$, the analytical high-$k$ tail obeys
> $$
> \left|\frac{\mu_0 m_0^e}{4\pi}\int_{K_{\mathrm{cut}}}^\infty k^2 J_1(kx) e^{-2 h k} g(k)\, dk\right| \le \frac{\mu_0 m_0^e M}{4\pi}\, e^{-2 h_{\min} K_{\mathrm{cut}}} \left(\frac{K_{\mathrm{cut}}^2}{2 h_{\min}} + \frac{2 K_{\mathrm{cut}}}{(2 h_{\min})^2} + \frac{2}{(2 h_{\min})^3}\right) \le 1.57 \times 10^{-66} M\,\mathrm{nT}
> \tag{4.6}
> $$
> (strictly $< 10^{-59}\,\mathrm{nT}$ even for $M = 10^6$). Solving the exact convex minimax linear program (4.5) on $[k_d, K_{\mathrm{cut}}]$ with HiGHS (Suite 5) yields the following **sign-conditional** minimax exclusions (**assuming** the reported positive sign of $y_j^{(\mathrm{Im})} = \operatorname{Im} B_x^{(r)}$ is taken at face value in the $\exp(-i\omega t)$ convention):

| Frequency $f_d$ [Hz] | $M = 1$ (Nonmagnetic) | $M = 10$ | $M = 10^2$ | $M = 10^4$ | $M = 10^6$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $12$ | **$55.32\sigma$** | $42.04\sigma$ | $24.28\sigma$ | $21.81\sigma$ | **$18.56\sigma$** |
| $15$ | **$71.56\sigma$** | $52.18\sigma$ | $39.19\sigma$ | $29.23\sigma$ | **$20.55\sigma$** |
| $20$ | **$97.43\sigma$** | $66.36\sigma$ | $49.01\sigma$ | $39.88\sigma$ | **$30.13\sigma$** |
| $25$ | **$138.97\sigma$** | $93.64\sigma$ | $67.80\sigma$ | $56.99\sigma$ | **$41.00\sigma$** |
| $50$ | **$405.48\sigma$** | $308.55\sigma$ | $180.81\sigma$ | $135.59\sigma$ | **$101.71\sigma$** |

**Implication (Sign-Conditional):** *If* the reported positive sign of $\operatorname{Im} B_x^{(r)}$ is taken at face value in the $\exp(-i\omega t)$ convention, even abandoning microscopic solid-state physics entirely and granting an arbitrary passive reflection function with million-fold evanescent amplification leaves the reported positive $\operatorname{Im} B_x^{(r)}$ profiles excluded at **$18.56\sigma\text{--}101.71\sigma$**. (As discussed in Section 5.3(a), under the alternative hypothesis $\varphi_{\mathrm{Maxwell}}^{(r)} = -\theta_{\mathrm{SR830}}$ these sign-conditional exclusions are lifted, though the $8.9\%\text{--}41.3\%$ amplitude deficit remains unexplained.)

---

### Theorem 4 (Passivity Violation & Low-Frequency Breakdown of Phenomenological KM Models)

Klimchitskaya & Mostepanenko (2022) [Phys. Rev. A **105**, 012805, arXiv:2112.07283] proposed the phenomenological 3D nonlocal permittivities
$$
\varepsilon_T^{\mathrm{KM}}(\omega, k) = \varepsilon_c(\omega) - \frac{\omega_p^2}{\omega(\omega + i\gamma)}\left(1 + i\frac{v^{\mathrm{Tr}} k}{\omega}\right), \qquad \varepsilon_L^{\mathrm{KM}}(\omega, k) = \varepsilon_c(\omega) - \frac{\omega_p^2}{\omega(\omega + i\gamma)}\left(1 + i\frac{v^{\mathrm{L}} k}{\omega}\right)^{-1},
\tag{4.7}
$$
with $v^{\mathrm{Tr}} = v^{\mathrm{L}} = \frac{3}{2} v_F$.

> **Statement.**
> 1. **Violation of Passivity (Negative Dissipation):** For all real $\omega > 0$ (below core-electron absorption $\operatorname{Im}\varepsilon_c = 0$), the imaginary part of $\varepsilon_T^{\mathrm{KM}}(\omega, k)$ is
>    $$
>    \operatorname{Im}\varepsilon_T^{\mathrm{KM}}(\omega, k) = \frac{\omega_p^2}{\omega(\omega^2 + \gamma^2)}\left(\gamma - v^{\mathrm{Tr}} k\right).
>    \tag{4.8}
>    $$
>    Hence $\operatorname{Im}\varepsilon_T^{\mathrm{KM}}(\omega, k) < 0$ (negative real conductivity $\operatorname{Re}\sigma_T^{\mathrm{KM}} < 0$, active energy generation!) for **every** wave number $k > k_c \equiv \gamma / v^{\mathrm{Tr}}$, independent of $\omega$. In Au ($\hbar\gamma = 35\,\mathrm{meV}$, $v^{\mathrm{Tr}} = \frac{3}{2} \times 1.78 \times 10^6\,\mathrm{m/s}$), $k_c = 1.992 \times 10^7\,\mathrm{m}^{-1}$ lies **below** the optical skin-depth wave number $k_p = \omega_p/c = 4.561 \times 10^7\,\mathrm{m}^{-1}$ that dominates the specular impedance integral (3.1); in Cu, $k_c = 8.195 \times 10^6\,\mathrm{m}^{-1}$ (Suite 1: $\operatorname{Im}\varepsilon_T^{\mathrm{KM}}(\text{Au}, 10^{13}, k_p) = -4.381 \times 10^5 < 0$; $\operatorname{Im}\varepsilon_T^{\mathrm{KM}}(\text{Cu}, 50\,\mathrm{Hz}, 2 k_c) = -2.069 \times 10^{16} < 0$).
> 2. **Low-Frequency Meissner-Mirror Breakdown:** Because $\varepsilon_T^{\mathrm{KM}}(\omega, k) \sim -\frac{\omega_p^2 v^{\mathrm{Tr}} k}{\gamma \omega^2}$ has an unphysical $1/\omega^2$ double pole of strength $B_{\mathrm{KM}} = \frac{\omega_p^2 v^{\mathrm{Tr}}}{\gamma c^2} = 1.703 \times 10^8\,\mathrm{m}^{-1}$ in Cu, its TE reflection amplitude at $12\text{--}50\,\mathrm{Hz}$ ($k_\parallel \sim 20\,\mathrm{m}^{-1} \ll B_{\mathrm{KM}}$) collapses to
>    $$
>    R_s^{\mathrm{KM}}(\omega_d, k_\parallel) \simeq \frac{2 k_\parallel \ln(2 B_{\mathrm{KM}}/k_\parallel) - \pi B_{\mathrm{KM}}}{2 k_\parallel \ln(2 B_{\mathrm{KM}}/k_\parallel) + \pi B_{\mathrm{KM}}} = -0.99999850 + \mathcal{O}(10^{-15})i,
>    \tag{4.9}
>    $$
>    indistinguishable from a lossless superconducting Meissner screen ($R_s^{\mathrm{plasma}} = -0.99999893 + 0i$). This overpredicts Dhital et al.'s field amplitude by **$+41.4\%$ to $+117.3\%$** and predicts zero phase shift ($\varphi \approx 0.00^\circ$), worsening $\chi^2/\mathrm{dof}(|B_x^{(r)}|)$ by $13\times$ over local Drude ($845.5$ vs $64.9$).

**Proof.** Eq. (4.8) follows directly from multiplying out $-\frac{\omega_p^2}{\omega(\omega + i\gamma)}(1 + i\frac{v^{\mathrm{Tr}} k}{\omega}) = -\frac{\omega_p^2(\omega - i\gamma)(\omega + i v^{\mathrm{Tr}} k)}{\omega^2(\omega^2 + \gamma^2)}$, whose imaginary part is $\frac{\omega_p^2 \omega(\gamma - v^{\mathrm{Tr}} k)}{\omega^2(\omega^2 + \gamma^2)}$. Eq. (4.9) follows immediately from substituting $\varepsilon_T^{\mathrm{KM}}(\omega, k)\frac{\omega^2}{c^2} \to -B_{\mathrm{KM}} k$ into (3.1) and integrating $\frac{2}{\pi}\int_0^\infty \frac{dk_z}{k^2 + B_{\mathrm{KM}} k} = \frac{2}{\pi\sqrt{B_{\mathrm{KM}}^2 - k_\parallel^2}}\ln\frac{B_{\mathrm{KM}} + \sqrt{B_{\mathrm{KM}}^2 - k_\parallel^2}}{k_\parallel}$. $\blacksquare$

---

### Proposition 5 (Microscopic Scale Separation in $10^7 < c k_\parallel/\omega < 10^9$)

In copper at $f_d \in [12, 50]\,\mathrm{Hz}$ ($\omega_p = 1.12 \times 10^{16}\,\mathrm{rad/s}$, $\gamma = 1.93 \times 10^{13}\,\mathrm{rad/s}$ from $\sigma_{\mathrm{Cu}} = 5.77 \times 10^7\,\mathrm{S/m}$, $v_F = 1.57 \times 10^6\,\mathrm{m/s}$, $\ell = v_F/\gamma = 81.35\,\mathrm{nm}$), the electromagnetic skin depth is $\delta = \sqrt{2/(\mu_0 \sigma \omega_d)} \in [9.38, 19.15]\,\mathrm{mm}$, while $k_\parallel \sim 1/h \sim 20\,\mathrm{m}^{-1}$. Although $c k_\parallel / \omega_d \sim 10^8 \gg 1$, the microscopic nonlocality parameter governing electron transport is NOT $c k_\parallel / \omega_d$, but rather the ratio of the electron mean free path $\ell$ to the field penetration scale $\min(\delta, k_\parallel^{-1})$:
$$
\frac{\ell}{\delta} \in [4.25 \times 10^{-6},\, 8.67 \times 10^{-6}], \qquad k_\parallel \ell \approx 1.6 \times 10^{-6} \ll 1.
$$
Consequently, exact asymptotic expansion of (3.1), (3.4), and (3.6) gives three hierarchical perturbation scales (verified explicitly in Suite 3 at $k_\parallel = 20\,\mathrm{m}^{-1}$):
* **Specular Boltzmann–Chambers (half-space or finite slab) & hydrodynamic:** $\left|R_s^{\mathrm{BC,spec}} - R_s^{\mathrm{Drude}}\right| = \mathcal{O}((\ell/\delta)^2) = 1.32 \times 10^{-12}$ ($12\,\mathrm{Hz}$) to $3.39 \times 10^{-12}$ ($50\,\mathrm{Hz}$).
* **Diffuse Wiener–Hopf Boltzmann–Chambers:** $\left|R_s^{\mathrm{BC,diff}} - R_s^{\mathrm{Drude}}\right| = \mathcal{O}(\ell/\delta) = 4.14 \times 10^{-7}$ ($12\,\mathrm{Hz}$) to $5.05 \times 10^{-7}$ ($50\,\mathrm{Hz}$).
* **Quantum Lindhard–Mermin / Kliewer–Fuchs (Landau diamagnetism):** $\left|R_s^{\mathrm{KF,spec}} - R_s^{\mathrm{Drude}}\right| = \mathcal{O}(|\chi_L|) = 3.52 \times 10^{-7}$ ($12\,\mathrm{Hz}$) to $2.09 \times 10^{-7}$ ($50\,\mathrm{Hz}$).

Every causal microscopic mechanism shifts the reflected field $B_x^{(r)}$ by at most $2.1 \times 10^{-4}\,\mathrm{nT}$—over $10^5$ times smaller than the reported $20\text{--}109\,\mathrm{nT}$ anomalies!

---

## 5. Regime A: Quantitative Comparison Against Dhital et al. (2026)

### 5.1 Experimental Dataset & Combined Uncertainties

All 150 complex reflected-field data points ($|B_x^{(r)}|$, $\operatorname{Re} B_x^{(r)}$, $\operatorname{Im} B_x^{(r)}$ with $67\%$ CL error bars) and all 60 directly measured phase points ($\varphi^{(r)}$ at $h = 42, 62\,\mathrm{mm}$ with $67\%$ CL error bars) were extracted directly from the vector graphics of Dhital et al. (2026) [arXiv:2611.25856, Figs. 4–7] and cross-verified to $< 0.0012\,\mathrm{nT}$ ($\left|\sqrt{\mathrm{Re}^2 + \mathrm{Im}^2} - |B|\right|$) and $< 0.0008^\circ$ ($\left|\varphi_{\mathrm{Fig.5}} - \operatorname{atan2}(\mathrm{Im}, \mathrm{Re})\right|$). Following Dhital et al. (2026), we combine experimental $67\%$ CL uncertainties in quadrature with the theoretical geometric uncertainty ($\delta h = \delta x = 0.2\,\mathrm{mm}$) and conductivity/moment uncertainty ($0.6\%$, matching their plotted theoretical bands).

### 5.2 Benchmark Point & Full 150-Point Model Comparison (Suite 4)

At the highest-signal benchmark point $(f = 12\,\mathrm{Hz},\ h = 42\,\mathrm{mm},\ x = 42\,\mathrm{mm})$:

| Model | $|B_x^{(r)}|$ [nT] | $\operatorname{Re} B_x^{(r)}$ [nT] | $\operatorname{Im} B_x^{(r)}$ [nT] | $\varphi^{(r)}$ [deg] | $\|B - B_{\mathrm{Drude}}\|$ [nT] |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Dhital et al. (2026) Expt** | $202.930 \pm 2.710$ | $171.340 \pm 3.357$ | $+108.735 \pm 2.130$ | $+32.40 \pm 0.40$ | — |
| **Local Drude ($D = 2.5\,\mathrm{cm}$)** | $223.361$ | $185.985$ | $-123.692$ | $-33.63$ | $0$ |
| **BC Specular Slab ($D = 2.5\,\mathrm{cm}$)** | $223.361$ | $185.985$ | $-123.692$ | $-33.63$ | $7.55 \times 10^{-10}$ |
| **BC Diffuse (Wiener–Hopf)** | $223.361$ | $185.985$ | $-123.692$ | $-33.63$ | $2.07 \times 10^{-4}$ |
| **KF Quantum (Landau)** | $223.361$ | $185.985$ | $-123.692$ | $-33.63$ | $2.09 \times 10^{-4}$ |
| **KM Phenomenological (2022)** | $431.711$ | $431.711$ | $-0.000$ | $-0.00$ | $2.75 \times 10^{2}$ |
| **Local Plasma (Lossless)** | $431.712$ | $431.712$ | $+0.000$ | $+0.00$ | $2.75 \times 10^{2}$ |

Across all **150 complex data points** (Suite 4):

| Model | $\chi^2/\mathrm{dof}\,(|B_x^{(r)}|)$ | $\chi^2/\mathrm{dof}\,(\operatorname{Re} B_x^{(r)})$ | $\chi^2/\mathrm{dof}\,(\operatorname{Im} B_x^{(r)})$ | Relative $|B_x^{(r)}|$ Excess [%] | Median $|\Delta\varphi|$ [deg] |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **First-Principles BC / KF / Local Drude** | $64.9$ | $21.1$ | $10905.6$ | $[+8.9\%,\ +41.3\%]$ | $43.29^\circ$ |
| **KM Phenomenological (2022)** | $845.5$ | $533.6$ | $18398.8$ | $[+41.4\%,\ +117.3\%]$ | $21.00^\circ$ |
| **Local Plasma** | $845.5$ | $533.6$ | $18398.8$ | $[+41.4\%,\ +117.3\%]$ | $21.00^\circ$ |

### 5.3 Experimental Systematics Diagnostics (Suite 6)

Because Theorems 1–3 rule out **every** passive planar medium (not merely Drude or BC) as a physical explanation of $\operatorname{Im} B_x^{(r)} > 0$ **if** the reported sign is taken at face value in the $e^{-i\omega t}$ convention, we examine two experimental hypotheses/diagnostics.

#### (a) Phase-Convention Hypothesis: SR830 ($e^{+i\omega t}$) vs. Maxwell ($e^{-i\omega t}$) and Dhital et al.'s Sec. IV $RC$/$RL$ Check

Consider the induced copper eddy-current loop directly in **real time** (no complex convention required). For the vertical source dipole $\mathbf{m}_e(t) = -m_0^e \hat{\mathbf{z}}\cos(\omega_d t)$, the downward incident flux through the plate is $\Phi_{\mathrm{inc}}(t) = -\Phi_0 \cos(\omega_d t)$ ($\Phi_0 > 0$). By Faraday's law, the induced current obeys $L\dot{I} + R I = -\dot{\Phi}_{\mathrm{inc}} = -\Phi_0 \omega_d \sin(\omega_d t)$, whose exact steady-state solution is
$$
I(t) = \frac{\Phi_0 \omega_d}{\sqrt{R^2 + \omega_d^2 L^2}}\,\cos\!\big(\omega_d t + \theta_{\mathrm{lead}}\big), \qquad \theta_{\mathrm{lead}} = +\arctan\!\left(\frac{R}{\omega_d L}\right) \in \left(0, +\frac{\pi}{2}\right).
\tag{5.1}
$$
At $R = 0$ (ideal conductor), $I(t) = +(\Phi_0/L)\cos(\omega_d t)$ generates the positive reflected field $+B_0 \cos(\omega_d t)$ in phase with the Fig. 3(a) zeroing reference. Turning on finite resistance $R > 0$ shifts $I(t)$ and $B_x^{(r)}(t)$ **earlier in time** (a genuine **phase lead** $\theta_{\mathrm{lead}} > 0$):
$$
B_x^{(r)}(t) = |B_x^{(r)}|\cos\!\big(\omega_d t + \theta_{\mathrm{lead}}\big).
\tag{5.2}
$$
The SR830 DSP lock-in amplifier used by Dhital et al. (2026) demodulates in the standard electrical-engineering $e^{+i\omega_d t}$ convention, where phase lead reads **positive** ($\theta_{\mathrm{SR830}} = +\theta_{\mathrm{lead}} > 0$). Expressing the exact same real signal (5.2) in the physics $\exp(-i\omega_d t)$ phasor convention of Dhital et al.'s Eq. (20) ($\Phi_s^{(r)} \propto e^{-i\omega_d t + i\varphi_0 + i\varphi_{\mathrm{add}} + i\varphi^{(r)}}$) gives
$$
\cos\!\big(\omega_d t + \theta_{\mathrm{lead}}\big) = \operatorname{Re}\!\left[e^{-i\omega_d t - i\theta_{\mathrm{lead}}}\right] \implies \boxed{\varphi_{\mathrm{Maxwell}}^{(r)} = -\theta_{\mathrm{SR830}} < 0.}
\tag{5.3}
$$

**Comparison with Dhital et al. (2026), Sec. IV ($RC$/$RL$ Calibration Statement):** In Sec. IV of arXiv:2611.25856v1 (following Eqs. (13)–(16), which use the $e^{-i\omega_d t}$ convention and subtract $\varphi_s - \varphi_0 = \varphi_{\mathrm{add}} + \pi/2$), Dhital et al. explicitly state:
> *"The sign and value of the phase measured by the Lock-in amplifier were tested and confirmed by measuring voltages and currents of $RC$ and $RL$ electric circuits with known values of $R$, $L$ and $C$."*

Because the paper does not report the numerical signed readings of those $RC$ and $RL$ tests, nor explicitly state which time-harmonic convention ($e^{+i\omega t}$ vs. $e^{-i\omega t}$) was used to assign the expected sign of voltage-relative-to-current in the calibration (note that in standard $e^{+i\omega t}$ circuit theory, $V_L = +i\omega L I$ leads $I$ by $+\pi/2$, which matches the SR830's positive readout for a leading signal, whereas in the $e^{-i\omega t}$ convention used in Eqs. (13)–(16) and (20)–(22), $V_L = -i\omega L I$ carries phase $-\pi/2$), we **cannot** determine from the published text alone whether a minus sign was lost between the lock-in readout and Eq. (22). We therefore treat Eq. (5.3) strictly as a **data-consistent phase-convention hypothesis**, rather than as an established or proven error in Dhital et al.'s analysis.

Testing the reversed-sign hypothesis (5.3) against the dataset (Suite 6) produces a striking reduction in phase residuals:

* **All 150 complex points:** Median $|\Delta\varphi|$ drops from **$43.29^\circ$** (range $[24.26^\circ, 66.03^\circ]$) to **$0.98^\circ$** (range $[0.01^\circ, 4.99^\circ]$); $\chi^2/\mathrm{dof}(\operatorname{Im} B_x^{(r)})$ drops by **$120.6\times$** ($10905.6 \to 90.4$, with the remaining tension driven by the amplitude deficit and $\sim 1^\circ$ phase offset).
* **All 60 directly measured Fig. 5 phase points ($67\%$ CL):** $\chi^2/\mathrm{dof}(\varphi)$ drops by **$1642\times$** ($22824.1 \to 13.9$, with $18/60$ points inside $2\sigma$ and a remaining $\sim 1^\circ$ systematic offset).

Crucially, **even if this phase-convention hypothesis were confirmed**, it changes only the sign of $\varphi^{(r)}$ and $\operatorname{Im} B_x^{(r)}$ and leaves the **$8.9\%\text{--}41.3\%$ amplitude deficit in $|B_x^{(r)}|$** completely unexplained by the derived Boltzmann–Chambers, Wiener–Hopf, and Kliewer–Fuchs responses.

#### (b) Exact 3D Finite Lateral Plate Size Diagnostic

Dhital et al.'s copper plate is finite ($30 \times 30 \times 2.5\,\mathrm{cm}^3$), whereas Eq. (1.1) assumes an infinite slab. Discretizing a thick axisymmetric copper disk of thickness $D = 2.5\,\mathrm{cm}$ and equal-area radius $R = \sqrt{30^2/\pi} = 16.9\,\mathrm{cm}$ into $N_r \times N_z = 45 \times 8$ coaxial current rings coupled via exact complete elliptic-integral mutual inductances (Suite 6, verified against the infinite-slab Sommerfeld integral to $< 0.21\%$ at $R = 60\,\mathrm{cm}$) shows:

| $(f, h, x)$ | $R = 60\,\mathrm{cm}$ vs Infinite Slab | Finite Disk $R = 16.9\,\mathrm{cm}$ Shift in $|B_x^{(r)}|$ | Finite Disk Shift in $\varphi$ |
| :---: | :---: | :---: | :---: |
| $(12\,\mathrm{Hz},\ 42\,\mathrm{mm},\ 42\,\mathrm{mm})$ | $-0.10\%$ | $+0.22\%$ | $+0.24^\circ$ |
| $(12\,\mathrm{Hz},\ 62\,\mathrm{mm},\ 62\,\mathrm{mm})$ | $-0.03\%$ | $+1.24\%$ | $+0.28^\circ$ |
| $(50\,\mathrm{Hz},\ 42\,\mathrm{mm},\ 42\,\mathrm{mm})$ | $-0.21\%$ | $+0.13\%$ | $+0.16^\circ$ |
| $(50\,\mathrm{Hz},\ 62\,\mathrm{mm},\ 62\,\mathrm{mm})$ | $-0.13\%$ | $+0.76\%$ | $+0.17^\circ$ |

Thus finite lateral plate truncation shifts $|B_x^{(r)}|$ slightly *upward* by at most $+1.24\%$ and **cannot** explain the observed $8.9\%\text{--}41.3\%$ downward amplitude deficit of $|B_x^{(r)}|$ (which increases systematically with $h$, pointing instead toward calibration/geometric systematics such as finite emitter/sensor coil size, ferrite-core mutual coupling, effective area calibration, or shielding by the stainless-steel support tubes rather than bulk copper electrodynamics).

---

## 6. Regime B: Precision Metallic Casimir-Force Benchmarks in Lifshitz Theory

We now apply the **exact same** microscopic nonlocal dielectric responses ($\varepsilon_{T, L}^{\mathrm{BC}}$ and $\varepsilon_T^{\mathrm{KF}}$) and surface boundary prescriptions (specular (3.2) and diffuse Wiener–Hopf (3.6)) inside the exact Lifshitz formulas for two identical parallel metallic half-spaces at separation $a$ and temperature $T$ (Lifshitz 1955/1956; Esquivel & Svetovoy 2004; Svetovoy & Esquivel 2005):
$$
\mathcal{F}(a, T) = \frac{k_B T}{2\pi} \sum_{l=0}^{\infty}{\vphantom{\sum}}' \int_0^\infty k_\parallel\, dk_\parallel \sum_{\alpha \in \{\mathrm{TM}, \mathrm{TE}\}} \ln\!\left[1 - r_\alpha^2(i\xi_l, k_\parallel)\, e^{-2 a q_l}\right],
\tag{6.1a}
$$
$$
P(a, T) = -\frac{k_B T}{\pi} \sum_{l=0}^{\infty}{\vphantom{\sum}}' \int_0^\infty q_l k_\parallel\, dk_\parallel \sum_{\alpha \in \{\mathrm{TM}, \mathrm{TE}\}} \frac{r_\alpha^2(i\xi_l, k_\parallel)\, e^{-2 a q_l}}{1 - r_\alpha^2(i\xi_l, k_\parallel)\, e^{-2 a q_l}},
\tag{6.1b}
$$
with Matsubara frequencies $\xi_l = 2\pi k_B T l / \hbar$ and $q_l = \sqrt{k_\parallel^2 + \xi_l^2/c^2}$. Sphere–plate forces and force gradients are obtained via the proximity force approximation $F(a) = 2\pi R \mathcal{F}(a)$ and $F'(a) = -2\pi R P(a)$ with the published roughness corrections and beyond-PFA allowances ($a/R$). Gold's interband core permittivity $\varepsilon_c(i\xi)$ uses the 6-oscillator Palik parametrization of Decca et al. (2007) [Eur. Phys. J. C **51**, 963; arXiv:1003.0068 Table I] with standard Fermi velocity $v_{F,\mathrm{Au}} = 1.40 \times 10^6\,\mathrm{m/s}$ (and $v_{F,\mathrm{Au}} = 1.77\text{--}1.78 \times 10^6\,\mathrm{m/s}$, $v^{\mathrm{Tr, L}} = \frac{3}{2}v_F$ for the exact reproduction of `KM_spec` per Klimchitskaya & Mostepanenko (2022)).

### 6.1 Static ($l = 0$) Matsubara Reflection Coefficients & Sign of Nonlocal Shifts

At $l = 0$ ($\xi_0 = 0$), Eq. (2.4b) gives exact static Thomas–Fermi screening $\varepsilon_L^{\mathrm{BC}}(0, k) = \varepsilon_c(0) + k_{\mathrm{TF}}^2/k^2$, yielding
$$
r_{\mathrm{TM}}^{\mathrm{BC}}(0, k_\parallel) = \frac{\sqrt{\varepsilon_c(0)\big(\varepsilon_c(0) k_\parallel^2 + k_{\mathrm{TF}}^2\big)} - k_\parallel}{\sqrt{\varepsilon_c(0)\big(\varepsilon_c(0) k_\parallel^2 + k_{\mathrm{TF}}^2\big)} + k_\parallel} < 1,
$$
whereas for the TE mode, exact zero-Matsubara reflection amplitudes at $k_\parallel = 5 \times 10^6\,\mathrm{m}^{-1}$ (Suite 7) are:
$$
r_{\mathrm{TE}}^{\mathrm{Drude}}(0) = 0, \qquad r_{\mathrm{TE}}^{\mathrm{BC,spec}}(0) = 0, \qquad r_{\mathrm{TE}}^{\mathrm{BC,diff}}(0) = 0, \qquad r_{\mathrm{TE}}^{\mathrm{KF,Landau}}(0) = -1.78 \times 10^{-6},
$$
in stark contrast to the non-passive/lossless models $r_{\mathrm{TE}}^{\mathrm{KM}}(0) = -0.7956$ and $r_{\mathrm{TE}}^{\mathrm{plasma}}(0) = -0.8035$.

Furthermore, at every $l \ge 1$, because $f_T(v) < 1$ (anomalous skin-effect weakening of screening at finite $k$), $\varepsilon_T^{\mathrm{BC}}(i\xi_l, k) < \varepsilon^{\mathrm{Drude}}(i\xi_l)$, which reduces $|r_{\mathrm{TE}}(i\xi_l, k_\parallel)|$ and $r_{\mathrm{TM}}(i\xi_l, k_\parallel)$ below local Drude; diffuse surface scattering reduces $|r_{\mathrm{TE}}|$ still further ($Z_s^{\mathrm{diff}} > Z_s^{\mathrm{spec}}$). Therefore, **every first-principles causal nonlocal model predicts a slightly SMALLER Casimir attraction than local Drude** (moving *away* from the experimental Au–Au data, confirming Esquivel & Svetovoy (2004)).

### 6.2 Quantitative Comparison Across All Three Precision Au–Au Casimir Benchmarks (Suite 7)

All 6 models are evaluated via 64-point hyperbolic $k_z = k_\parallel \sinh\chi$ quadrature ($\chi \in [0, 24]$, converged to $10\text{--}11$ significant digits) and 64-point Matsubara-momentum quadrature (verified against the exact classical ideal-metal limit to $2.41 \times 10^{-3}$ at $a = 20\,\mu\mathrm{m}$, and against the full spectral KF integral to $4.31 \times 10^{-6}$).

#### Benchmark 1: Decca et al. (2007) — Au–Au Effective Casimir Pressure
*Phys. Rev. D **75**, 077101 (arXiv:hep-ph/0703290); 30 points spanning $162.03\text{--}745.98\,\mathrm{nm}$, $T = 295\,\mathrm{K}$, $\hbar\omega_p = 8.9\,\mathrm{eV}$, $\hbar\gamma = 35.7\,\mathrm{meV}$, roughness $\delta_p = 3.6\,\mathrm{nm}$, $\delta_s = 1.9\,\mathrm{nm}$, combined $95\%$ CL (experimental + $0.5\%$ optical + $\delta a = 0.6\,\mathrm{nm}$).*

| Model | $\chi^2/\mathrm{dof}$ ($1\sigma$) | Points in $95\%$ Band | $\max |z|$ ($1\sigma$) | Shift vs Local Drude [%] |
| :--- | :---: | :---: | :---: | :---: |
| **Local Drude** | $65.15$ | $0 / 30\ (0\%)$ | $12.89$ | $[+0.000\%,\ +0.000\%]$ |
| **BC Specular** | $66.15$ | $0 / 30\ (0\%)$ | $12.97$ | $[-0.074\%,\ -0.032\%]$ |
| **BC Diffuse (WH)** | $72.06$ | $0 / 30\ (0\%)$ | $13.51$ | $[-0.354\%,\ -0.244\%]$ |
| **KF Quantum (Landau)** | $66.14$ | $0 / 30\ (0\%)$ | $12.97$ | $[-0.074\%,\ -0.032\%]$ |
| **KM Specular (2022)** *(non-passive)* | $0.22$ | $30 / 30\ (100\%)$ | $0.90$ | $[+3.436\%,\ +12.737\%]$ |
| **Local Plasma** *(lossless)* | $0.14$ | $30 / 30\ (100\%)$ | $1.16$ | $[+3.073\%,\ +13.184\%]$ |

#### Benchmark 2: Liu et al. (2019) — Ultraclean AFM Au–Au Casimir Force Gradient
*Phys. Rev. A **100**, 052511 (arXiv:1911.00703); 30 points ($18$ at $A = 10\,\mathrm{nm}$ on $251\text{--}956\,\mathrm{nm}$, $\delta a = 0.5\,\mathrm{nm}$; $12$ at $A = 20\,\mathrm{nm}$ on $600\text{--}1297\,\mathrm{nm}$, $\delta a = 1.1\,\mathrm{nm}$), $R = 43.466\,\mu\mathrm{m}$, $T = 293.15\,\mathrm{K}$, $\hbar\omega_p = 9.0\,\mathrm{eV}$, $\hbar\gamma = 35.0\,\mathrm{meV}$, roughness $\delta_s = 1.13\,\mathrm{nm}$, $\delta_p = 1.08\,\mathrm{nm}$, combined $67\%$ CL.*

| Model | $\chi^2/\mathrm{dof}$ ($1\sigma$) | Points in $67\%$ Band | $\max |z|$ ($1\sigma$) | Shift vs Local Drude [%] |
| :--- | :---: | :---: | :---: | :---: |
| **Local Drude** | $6.38$ | $8 / 30\ (27\%)$ | $4.42$ | $[+0.000\%,\ +0.000\%]$ |
| **BC Specular** | $6.47$ | $8 / 30\ (27\%)$ | $4.48$ | $[-0.055\%,\ -0.025\%]$ |
| **BC Diffuse (WH)** | $7.03$ | $7 / 30\ (23\%)$ | $4.75$ | $[-0.344\%,\ -0.177\%]$ |
| **KF Quantum (Landau)** | $6.47$ | $8 / 30\ (27\%)$ | $4.48$ | $[-0.055\%,\ -0.025\%]$ |
| **KM Specular (2022)** *(non-passive)* | $0.18$ | $30 / 30\ (100\%)$ | $0.89$ | $[+4.863\%,\ +23.369\%]$ |
| **Local Plasma** *(lossless)* | $0.15$ | $30 / 30\ (100\%)$ | $0.76$ | $[+4.547\%,\ +24.193\%]$ |

#### Benchmark 3: Bimonte et al. (2021) — Differential MTO Au–Au Casimir Force
*Universe **7**, 93 (arXiv:2104.03857) / arXiv:2112.07283 Fig. 2; ALL 40 points spanning $1.001\text{--}4.900\,\mu\mathrm{m}$, $R = 149.7\,\mu\mathrm{m}$, $T = 295.25\,\mathrm{K}$, $\hbar\omega_p = 9.0\,\mathrm{eV}$, $\hbar\gamma = 35.0\,\mathrm{meV}$, asymmetric $95\%$ CL (including patch-potential bounds + beyond-PFA $a/R$).*

| Model | $\chi^2/\mathrm{dof}$ ($1\sigma$) | Points in $95\%$ Band | $\max |z|$ ($1\sigma$) | Shift vs Local Drude [%] |
| :--- | :---: | :---: | :---: | :---: |
| **Local Drude** | $27.98$ | $0 / 40\ (0\%)$ | $6.69$ | $[+0.000\%,\ +0.000\%]$ |
| **BC Specular** | $27.99$ | $0 / 40\ (0\%)$ | $6.69$ | $[-0.024\%,\ -0.002\%]$ |
| **BC Diffuse (WH)** | $28.04$ | $0 / 40\ (0\%)$ | $6.69$ | $[-0.167\%,\ -0.003\%]$ |
| **KF Quantum (Landau)** | $27.99$ | $0 / 40\ (0\%)$ | $6.69$ | $[-0.024\%,\ -0.002\%]$ |
| **KM Specular (2022)** *(non-passive)* | $1.30$ | $40 / 40\ (100\%)$ | $1.88$ | $[+27.821\%,\ +95.738\%]$ |
| **Local Plasma** *(lossless)* | $1.11$ | $40 / 40\ (100\%)$ | $1.75$ | $[+28.734\%,\ +97.292\%]$ |

---

## 7. Unified Two-Regime Synthesis (Negative Result)

Putting both regimes side by side summarizes the negative / no-go finding for PC-002390 (Suite 8):

| Theoretical Framework | First-Principles? | Causal & Passive? | Regime A: Dhital et al. (2026) ($10^7 < c k_\parallel/\omega < 10^9$) | Regime B: Au–Au Casimir ($10^2 < c k_\parallel/\omega < 10^4$) |
| :--- | :---: | :---: | :--- | :--- |
| **Local Drude** | Local limit | **Yes** | **Excluded** ($\chi^2/\mathrm{dof}|B| = 64.9$, $\operatorname{Im} < 0$) | **Excluded** ($0/30,\, 8/30,\, 0/40$ in band) |
| **BC Specular (HS / Slab)** | **Yes** | **Yes** | **Excluded** ($\Delta R_s \sim 10^{-12}$, $\operatorname{Im} < 0$) | **Excluded** ($-0.002\%$ to $-0.074\%$ vs Drude) |
| **BC Diffuse (Wiener–Hopf)** | **Yes** | **Yes** | **Excluded** ($\Delta R_s \sim 5 \times 10^{-7}$, $\operatorname{Im} < 0$) | **Excluded** ($-0.003\%$ to $-0.354\%$ vs Drude) |
| **KF Quantum (Landau)** | **Yes** | **Yes** | **Excluded** ($\Delta R_s \sim 3 \times 10^{-7}$, $\operatorname{Im} < 0$) | **Excluded** ($-0.002\%$ to $-0.074\%$ vs Drude) |
| **KM Phenomenological (2022)** | No | **No** ($\operatorname{Im}\varepsilon_T < 0$ for $k > k_c$) | **Strongly excluded** ($\chi^2/\mathrm{dof}|B| = 845.5$, $+41\text{--}117\%$, $\varphi \approx 0^\circ$) | **Fits** ($30/30,\, 30/30,\, 40/40$; $\chi^2/\mathrm{dof} = 0.22,\, 0.18,\, 1.30$) |
| **Local Plasma** | No | Lossless limit | **Strongly excluded** ($\chi^2/\mathrm{dof}|B| = 845.5$, $+41\text{--}117\%$, $\varphi \approx 0^\circ$) | **Fits** ($30/30,\, 30/30,\, 40/40$; $\chi^2/\mathrm{dof} = 0.14,\, 0.15,\, 1.11$) |
| **ANY Passive Planar Medium** | Model-independent | **Yes** | **Sign-conditional exclusion by Thms. 1–3** ($\ge 116.8\text{--}405.5\sigma$ nonmag.; $\ge 18.6\text{--}101.7\sigma$ for $M \le 10^6$)* | Regime-dependent |

*\*These $\sigma$-level exclusions hold **only** if Dhital et al.'s reported positive sign of $\operatorname{Im} B_x^{(r)}$ is taken at face value in the $\exp(-i\omega t)$ convention.*

**Summary of Negative Result (What Remains Unexplained):** The derived first-principles, dissipative, causal, passive, spatially nonlocal metallic permittivities—Boltzmann–Chambers (specular half-space, specular finite slab, and diffuse Wiener–Hopf) and quantum Lindhard–Mermin / Kliewer–Fuchs (including equilibrium Landau orbital diamagnetism)—reduce essentially to local Drude theory in both regimes and do **not** reproduce either Dhital et al.'s (2026) measurements or the precision Au–Au Casimir-force data. Unconditionally, (i) every passive planar medium obeys $\operatorname{Im} R_s \ge 0$ (Theorem 1), with nonmagnetic quarter-disk confinement $R_s \in \mathcal{Q}_2$ (Theorem 2); (ii) KM (2022) violates passivity ($\operatorname{Im}\varepsilon_T^{\mathrm{KM}} < 0$ for $k > k_c$) and fails on $|B_x^{(r)}|$ ($\chi^2/\mathrm{dof} = 845.5$ vs. $64.9$ for Drude); (iii) microscopic Cu nonlocality at $12\text{--}50\,\mathrm{Hz}$ shifts $R_s$ by only $10^{-12}\text{--}5 \times 10^{-7}$ ($\le 2.1 \times 10^{-4}\,\mathrm{nT}$), and 3D finite-disk truncation shifts $|B_x^{(r)}|$ by only $+0.13\%\text{--}1.24\%$; and (iv) in the Au–Au Casimir regime, BC/KF/WH shift local Drude by only $-0.002\%$ to $-0.354\%$ (strictly away from the data). **Conditionally** on taking Dhital et al.'s reported sign of $\operatorname{Im} B_x^{(r)}$ at face value, Theorems 2–3 exclude passive planar media at $18.56\sigma\text{--}405.48\sigma$ ($4.1\times\text{--}649.1\times$ at $12\,\mathrm{Hz}$). Reversing the phase sign ($\varphi_{\mathrm{Maxwell}}^{(r)} = -\theta_{\mathrm{SR830}}$) is a data-consistent phase-convention hypothesis that cuts the 150-point median phase residual from $43.29^\circ$ to $0.98^\circ$ and Fig. 5 $\chi^2/\mathrm{dof}$ from $22824.1$ to $13.9$, though it cannot be asserted as an established error in light of Sec. IV's $RC$/$RL$ check. Plainly, **both the $8.9\%\text{--}41.3\%$ amplitude discrepancy in Dhital et al. (2026) and the Au–Au Casimir discrepancy remain unexplained** by the derived microscopic nonlocal responses.

---

## 8. Directly Opened & Verified Primary References

1. **M. Dhital, G. L. Klimchitskaya, V. M. Mostepanenko, and U. Mohideen**, *Precise experimental investigation of the reflection properties caused by s-polarized evanescent waves and the Casimir puzzle*, Phys. Rev. A (2026), doi:10.1103/3xtg-1bdt [arXiv:2611.25856].
2. **M. Dhital, G. L. Klimchitskaya, V. M. Mostepanenko, and U. Mohideen**, *Measurement of the unusual dielectric response to low-frequency s-polarized evanescent waves in metals with implications for the Casimir effect*, Europhys. Lett. **151**, 26002 (2025) [arXiv:2508.10534].
3. **G. L. Klimchitskaya and V. M. Mostepanenko**, *Theory-experiment comparison for the Casimir force between metallic test bodies: A spatially nonlocal dielectric response*, Phys. Rev. A **105**, 012805 (2022) [arXiv:2112.07283].
4. **G. L. Klimchitskaya and V. M. Mostepanenko**, *Current status of the problem of thermal Casimir force*, Int. J. Mod. Phys. A **37**, 2241002 (2022) [arXiv:2204.06290].
5. **B. Gralak, M. Lequime, M. Zerrad, and C. Amra**, *Phase retrieval of reflection and transmission coefficients from Kramers–Kronig relations*, J. Opt. Soc. Am. A **32**, 456 (2015) [arXiv:1401.0461].
6. **R. Esquivel and V. B. Svetovoy**, *Correction to the Casimir force due to the anomalous skin effect*, Phys. Rev. A **69**, 062102 (2004) [arXiv:quant-ph/0404073].
7. **R. S. Decca, D. López, E. Fischbach, G. L. Klimchitskaya, D. E. Krause, and V. M. Mostepanenko**, *Tests of new physics from precise measurements of the Casimir pressure between two gold-coated plates*, Phys. Rev. D **75**, 077101 (2007) [arXiv:hep-ph/0703290]; and *Novel constraints on light elementary particles and extra-dimensional physics from the Casimir effect*, Eur. Phys. J. C **51**, 963 (2007) [6-oscillator Au core parametrization verified via arXiv:1003.0068 Table I].
8. **M. Liu, J. Xu, G. L. Klimchitskaya, V. M. Mostepanenko, and U. Mohideen**, *Precision measurements of the gradient of the Casimir force between ultraclean metallic surfaces at larger separations*, Phys. Rev. A **100**, 052511 (2019) [arXiv:1911.00703].
9. **G. Bimonte, D. López, and R. S. Decca**, *Isoelectronic determination of the thermal Casimir force*, Phys. Rev. B **93**, 184434 (2016) [arXiv:1509.05349].
10. **G. Bimonte, B. Spreng, P. A. Maia Neto, G.-L. Ingold, G. L. Klimchitskaya, V. M. Mostepanenko, and R. S. Decca**, *Measurement of the Casimir Force between $0.2$ and $8\,\mu\mathrm{m}$: Experimental Procedures and Comparison with Theory*, Universe **7**, 93 (2021) [arXiv:2104.03857].
11. **G. E. H. Reuter and E. H. Sondheimer**, *The theory of the anomalous skin effect in metals*, Proc. R. Soc. A **195**, 336 (1948) [cited and verified via arXiv:quant-ph/0404073].
12. **J. Lindhard**, *On the properties of a gas of charged particles*, Dan. Mat. Fys. Medd. **28**, 1 (1954) [cited and verified via arXiv:2112.07283].
13. **K. L. Kliewer and R. Fuchs**, *Anomalous skin effect for specular electron scattering and optical experiments at non-normal angles of incidence*, Phys. Rev. **172**, 607 (1968); *Lindhard dielectric functions with a finite electron lifetime*, Phys. Rev. **181**, 552 (1969); *Optical properties of an electron gas: Further studies of a nonlocal description*, Phys. Rev. **185**, 905 (1969); *s-Polarized optical properties of metals*, Phys. Rev. B **2**, 2923 (1970) [verified via arXiv:quant-ph/0404073, arXiv:2112.07283, and APS index].
14. **N. D. Mermin**, *Lindhard dielectric function in the relaxation-time approximation*, Phys. Rev. B **1**, 2362 (1970) [cited and verified via arXiv:2112.07283].
15. **G. W. Ford and W. H. Weber**, *Electromagnetic interactions of molecules with metal surfaces*, Phys. Rep. **113**, 195 (1984) [cited and verified via arXiv:2112.07283].
16. **E. M. Lifshitz**, *The theory of molecular attractive forces between solids*, Zh. Eksp. Teor. Fiz. **29**, 94 (1955) [Sov. Phys. JETP **2**, 73 (1956)] [cited and verified via arXiv:2112.07283 and arXiv:2611.25856].
17. **M. A. Ordal, R. J. Bell, R. W. Alexander, L. L. Long, and M. R. Querry**, *Optical properties of fourteen metals in the infrared and far infrared*, Appl. Opt. **24**, 4493 (1985) [cited and verified via arXiv:2611.25856].
18. **E. D. Palik** (ed.), *Handbook of Optical Constants of Solids* (Academic Press, New York, 1985) [cited and verified via arXiv:2611.25856 and arXiv:2112.07283].
19. **V. B. Svetovoy and R. Esquivel**, *Nonlocal impedances and the Casimir entropy at low temperatures*, Phys. Rev. E **72**, 036113 (2005) [cited and verified via arXiv:2112.07283].
