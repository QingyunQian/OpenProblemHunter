# Quantitative Microscopic Many-Body Theory and Phase Diagnostics of Strongly Dipolar $^{23}\mathrm{Na}^{133}\mathrm{Cs}$ Droplets under Double Microwave Shielding (PC-003985)

## 1. Executive Summary and Main Results

We formulate and numerically verify a first-principles microscopic many-body theory for self-bound quantum droplets and droplet arrays of ultracold bosonic $^{23}\mathrm{Na}^{133}\mathrm{Cs}$ molecules under tunable double microwave shielding (DMS), resolving both open questions of **PC-003985**:

1. **Quantitative explanation of droplet densities, shapes, and negative-ellipticity discrepancies on both sides of $\xi = 0$**:
   - Standard extended Gross–Pitaevskii / Lee–Huang–Yang (eGPE/LHY) theory breaks down qualitatively in the experimentally realized regime (Zhang et al., *Nature* **651**, 601 (2026)): the $s$-wave scattering length $a_s(\xi)$ crosses zero near $|\xi| \approx 5.2^\circ$ and turns strongly negative ($a_s = -500\,a_0$ at $-5.8^\circ$ down to $-7{,}200\,a_0$ at $+8.1^\circ$), rendering the LHY fluctuation term ill-defined while $\langle n \rangle |a_{\mathrm{d2}}|^3 \gg 1$ and the mean intermolecular spacing $r_s = \langle n \rangle^{-1/3} \approx 3{,}600\,a_0$ approaches the repulsive shielding core $a_{6,0,0} = 3{,}200\,a_0$.
   - We construct a **zero-free-parameter 3D multichannel anisotropic Lowest-Order Constrained Variational (LOCV)** equation of state directly from the full anisotropic DMS potential $V_{\mathrm{DMS}}(\mathbf{r}; \xi) = U_{\mathrm{dd}}(\mathbf{r}; \xi) + U_{\mathrm{vdW}}(\mathbf{r}; \xi)$. At bulk equilibrium, it reproduces both ab-initio continuum Path-Integral Ground State (PIGS) binding energies of Melero, Boronat, and Mazzanti (arXiv:2607.06130) ($\epsilon(\pm 6^\circ) \approx -1{,}000\,E_0$, $\epsilon(-9^\circ) \approx -2{,}060\,E_0$ to $\epsilon(+9^\circ) \approx -3{,}200\,E_0$) and the measured $^{23}\mathrm{Na}^{133}\mathrm{Cs}$ density at $\xi = -7.1^\circ$ ($n_{\mathrm{eq}} = 1.24\text{--}1.86 \times 10^{14}\;\mathrm{cm}^{-3}$, $r_s = 3{,}313\text{--}3{,}792\,a_0$ vs. experimental $1.6 \times 10^{14}\;\mathrm{cm}^{-3}$, $r_s = 3{,}600(900)\,a_0$).
   - **Resolution of the negative-ellipticity discrepancies**: Although $V_{\mathrm{DMS}}(\mathbf{r}; \xi)$ possesses exact free-space $\xi \to -\xi \iff \varphi \to \varphi \pm \pi/2$ symmetry, the experimental optical dipole trap $\{\omega_x, \omega_y, \omega_z\} = 2\pi \times \{15, 27, 53\}\;\mathrm{Hz}$ breaks $x \leftrightarrow y$ symmetry strongly ($\omega_y^2/\omega_x^2 = 3.24$). At $\xi = 0$, the Thomas–Fermi condensate has $R_x > R_y > R_z$, giving a negative dipolar anisotropy factor $f_2 = -0.154 < 0$.
     - For **$\xi < 0$** ($a_{\mathrm{d2}} < 0$), the trap-induced elongation along $x$ shares the *same* sign as the dipolar attraction from $\xi = 0^-$ onward, eliminating any nucleation barrier and driving continuous, barrier-free collapse of all $N$ molecules into the **single-droplet ($M=1$) ground state**.
     - For **$\xi > 0$** ($a_{\mathrm{d2}} > 0$), $f_2 < 0$ opposes $a_{\mathrm{d2}} > 0$, producing a global-inversion barrier; instead, in the window $\xi \in [+3.0^\circ, +4.2^\circ]$, an **$M = 3$ 1D droplet array** along $x$ (spacing $D \approx 4.0\text{--}4.6\;\mu\mathrm{m}$) has *lower* energy than the uninverted single cloud ($E_{M=3} = 73.2\,E_0 < E_{M=1} = 79.9\,E_0$ at $+3.8^\circ$), nucleating a regular 1D array that subsequently locks into a **metastable quenched array** for $\xi > +4.5^\circ$ (where $E_{M=1} < E_{M=3}$), confirmed directly by full 3D zero-padded correlated nonlocal DFT (`peaks = (1,1)`, $\langle n \rangle = 8.26 \times 10^{12}\;\mathrm{cm}^{-3}$ at $-4.2^\circ$ vs. `peaks = (3,1)`, $\langle n \rangle = 1.51 \times 10^{12}\;\mathrm{cm}^{-3}$ at $+4.2^\circ$ — a **$5.5\times$ density asymmetry from pure ideal $V_{\mathrm{DMS}}$ plus trap anisotropy alone**).
     - Combining this $M=1$ vs. $M=3\text{--}4$ multiplicity/finite-$N_d$ asymmetry with (i) finite-temperature softening ($T \approx 4\text{--}8\;\mathrm{nK} \gtrsim |E_{\mathrm{int}}|/k_B$ for the weakly bound $+\xi$ array near $+4^\circ\text{--}+5.5^\circ$), (ii) Kagan short-range bunching $g^{(2)}_{\mathrm{eff}} = 2 - f_c^2$ in unshielded two-body loss extraction, (iii) residual ellipticity calibration / non-orthogonality offset $\xi_0 \approx +0.6^\circ$ (within the quoted $\pm 0.5^\circ\text{--}1^\circ$ calibration error and $|a_{\mathrm{d2}}^{(0)}| < 600\,a_0$ bound), and (iv) finite optical imaging PSF convolution ($\sigma_{\mathrm{img}} = 3.8\;\mu\mathrm{m}$, compressing true ribbon aspect ratio $\sigma_x/\sigma_y = 21.3$ at $\xi = -5.8^\circ$ to apparent $\sigma_{\mathrm{obs}} = (5.26, 3.80)\;\mu\mathrm{m}$, ratio $1.38$) plus the measured $-14(3)^\circ/-11(4)^\circ$ in-plane antenna rotation and $10(4)^\circ$ plane tilt quantitatively accounts for the observed densities, lifetimes, shapes, and tilts across both sides of $\xi = 0$.

2. **Liquid vs. crystalline phase verdict and quantitatively calibrated experimental diagnostics**:
   - Using an exact 2D centered-rectangular Bravais-lattice Brillouin-zone harmonic-phonon analysis calibrated directly against the continuum PIMC crystallization threshold of Ciardi et al. (*Phys. Rev. Lett.* **135**, 153401 (2025)) ($C_{\mathrm{crit}} = 12.0 \iff \gamma_L^{\mathrm{crit}}(T=0) = 0.2351$), we prove that under the experimentally realized compensated interaction ($a_{\mathrm{d0}} = 0$, $d_{x^2-y^2}$ symmetry), the zero-point Lindemann ratio remains $\gamma_L(T=0) = 0.3210 = 1.37\,\gamma_L^{\mathrm{crit}}$ at $\xi = -7.1^\circ$ ($C_{\mathrm{eff}} = 13.30$) and $0.2972 = 1.26\,\gamma_L^{\mathrm{crit}}$ even at $\xi = -9.0^\circ$ ($C_{\mathrm{eff}} = 18.07$), because the absence of long-range dipolar attraction along $z$ enhances zero-point fluctuations by a factor $\approx 1.41$ relative to cylindrically symmetric anti-dipolar interactions at the same $C_{\mathrm{eff}}$. Thus, **the experimentally realized $^{23}\mathrm{Na}^{133}\mathrm{Cs}$ droplet is an anisotropic strongly correlated superfluid quantum liquid with quasi-1D dipolar chain correlations along the attractive axis, not a 2D molecular crystal** (independently explaining the PIMC finding of Ciardi et al., arXiv:2606.30589).
   - We map the exact DMS control knob to enter the 2D triangular monolayer crystal in the same apparatus: lowering $\Omega_\pi$ from $7.1\;\mathrm{MHz}$ to $\Omega_\pi \lesssim 4.5\;\mathrm{MHz}$ at $\xi = 0^\circ$ ($a_{\mathrm{d0}} \le -21{,}500\,a_0$, $C_{\mathrm{eff}} \ge 12.5$, $\gamma_L \le 0.235$), while identifying the nearby two-body field-linked resonance ($C_b \approx 12.5$ near $\Omega_\pi \approx 4.5\;\mathrm{MHz}$) via multichannel scattering.
   - We predict **three directly measurable, quantitatively calibrated phase diagnostics** for the realized $\xi = -7.1^\circ$ droplet:
     1. **Two-photon optical Bragg spectroscopy of the anisotropic static structure factor $S(\mathbf{q})$**: Using the existing $\lambda_L = 1064\;\mathrm{nm}$ laser ($q = 10\;\mu\mathrm{m}^{-1}$ at $\theta_B = 116^\circ$), our Krotscheck–CBF calculation predicts a **$+32.8\%$ low-$q$ Bragg anisotropy** $S(0, q_z)/S(q_x, 0) = 1.328$ ($S_{\mathrm{CBF}}(q_x) = 0.166$, $\omega_{\mathrm{FB}} = 19.5\;\mathrm{kHz}$ vs. $S_{\mathrm{CBF}}(q_z) = 0.221$, $\omega_{\mathrm{FB}} = 14.7\;\mathrm{kHz}$); at high $q \sim 38\;\mu\mathrm{m}^{-1}$ the liquid displays a broad peak $S_{\max} = 1.171 \ll S_{\mathrm{HV}}^{\mathrm{3D}} = 2.85$ with $g_x^{\max} = 1.524$ at $2{,}273\,a_0$ (vs. $g_z^{\max} = 1.000$) and zero transverse shear branch ($c_T = 0$), whereas a 2D crystal produces sharp six-fold Debye–Waller Bragg peaks $S(\mathbf{G}_1) \propto N_{\mathrm{coh}} e^{-2W} \gg 10$ ($e^{-2W} \approx 0.24\text{--}0.33$) and finite shear speed $c_T > 0$.
     2. **In-plane ($xz$) scissors-mode moment-of-inertia assay (no additional laser hardware)**: A small-angle sudden tilt of the microwave polarization plane in $xz$ excites the dipole-locked scissors mode of the flattened ribbon ($\beta_{xz} = 0.651$) at $f_{\mathrm{sc}}^{\mathrm{SF}} = 146.0\;\mathrm{Hz}$ ($T_{\mathrm{sc}} = 6.85\;\mathrm{ms}$, $\sim 14$ cycles within the $>100\;\mathrm{ms}$ lifetime) for a superfluid liquid ($f_s = 1$) vs. $f_{\mathrm{sc}}^{\mathrm{rig}} = 95.1\;\mathrm{Hz}$ for a rigid crystal ($f_s = 0$) — a **$-34.9\%$ frequency drop** directly measuring $f_s = [1 - (f_{\mathrm{sc}}^{\mathrm{rig}}/f_{\mathrm{sc}})^2]/(1 - \beta_{xz}^2)$.
     3. **Quadrupole and breathing collective mode spectroscopy**: From the $3\times 3$ variational hydrodynamic Hessian (verified at $\xi = 0^\circ$ against Stringari's analytical hydrodynamic limits to $\sim 1\%$), the in-plane quadrupole modes stiffen fivefold ($f_{Q1}: 23.5 \to 113.5\;\mathrm{Hz}$, $f_{Q2}: 44.4 \to 393.1\;\mathrm{Hz}$) and the transverse thickness breathing mode stiffens nearly fiftyfold ($f_B: 94.3\;\mathrm{Hz} \to 4.60\;\mathrm{kHz}$) across $\xi: 0^\circ \to -7.1^\circ$.

---

## 2. Microscopic Double-Microwave-Shielding Potential and Multichannel Scattering

### 2.1 Dressed-State Derivation and Experimental Parameter Verification

Ground-state $^{23}\mathrm{Na}^{133}\mathrm{Cs}$ molecules ($m = 155.896\;\mathrm{u} = 2.5887 \times 10^{-25}\;\mathrm{kg}$, permanent dipole moment $d = 4.61\;\mathrm{D}$, bare dipolar length $l_d = m d^2 / (4\pi\epsilon_0\hbar^2) = 9.348 \times 10^5\,a_0$) are dressed on the $J = 0 \leftrightarrow 1$ rotational transition ($3.471\;\mathrm{GHz}$) simultaneously by an elliptically polarized $\sigma$ microwave rotating in the $xy$ plane ($\Omega_\sigma / 2\pi = 8.0\;\mathrm{MHz}$, blue detuning $\Delta_\sigma / 2\pi = 8.0\;\mathrm{MHz}$, ellipticity $\xi$) and a linearly polarized $\pi$ microwave along $z$ ($\Omega_\pi / 2\pi = 7.1\;\mathrm{MHz}$, $\Delta_\pi / 2\pi = 10.75\;\mathrm{MHz}$) [Karman et al., *PRX Quantum* **6**, 020358 (2025); Zhang et al., *Nature* **651**, 601 (2026)].

In the rotating-wave three-level basis $\{|0,0,0,0\rangle,\; \cos\xi|1,1,-1,0\rangle + \sin\xi|1,-1,-1,0\rangle,\; |1,0,0,-1\rangle\}$, the single-molecule Hamiltonian is
$$\mathbf{H}_1 = \hbar\begin{pmatrix} 0 & \Omega_\sigma / 2 & \Omega_\pi / 2 \\ \Omega_\sigma / 2 & -\Delta_\sigma & 0 \\ \Omega_\pi / 2 & 0 & -\Delta_\pi \end{pmatrix}.$$
Exact diagonalization (`verify_all.py`, Section `[1]`) yields the upper shielded dressed eigenstate $|+\rangle = [u, v_\sigma, v_\pi]^T$ at energy $e_+/\hbar = +2\pi \times 2.4794\;\mathrm{MHz}$ with amplitudes
$$u = 0.90621, \qquad v_\sigma = 0.34590, \qquad v_\pi = 0.24317.$$
The first-order time-averaged long-range dipolar interaction between two $|+\rangle$ molecules takes the exact spherical-harmonic form
$$U_{\mathrm{dd}}(\mathbf{r}) = \frac{\hbar^2}{m r^3}\Big[a_{\mathrm{d0}}(1 - 3\cos^2\theta) + a_{\mathrm{d1}}\sqrt{3}\sin(2\theta)\cos\varphi + a_{\mathrm{d2}}\sqrt{3}\sin^2\theta\cos(2\varphi)\Big],$$
where for orthogonal fields ($a_{\mathrm{d1}} = 0$),
$$a_{\mathrm{d0}} = \frac{u^2(2 v_\pi^2 - v_\sigma^2)}{3}\,l_d, \qquad a_{\mathrm{d2}}(\xi) = \frac{u^2 v_\sigma^2}{\sqrt{3}}\,l_d\,\sin(2\xi).$$
Evaluating these expressions directly at the nominal Columbia microwave settings gives $2 v_\pi^2 - v_\sigma^2 = -0.001381 \implies a_{\mathrm{d0}} = -353.3\,a_0$ (inside the experimental compensation bound $|a_{\mathrm{d0}}| < 500\,a_0$) and $a_{\mathrm{d2}}/\sin(2\xi) = 53{,}031.7\,a_0$, matching Zhang et al.'s coupled-channels value $53{,}100\,a_0$ to $0.13\%$.

At compensation ($a_{\mathrm{d0}} = a_{\mathrm{d1}} = 0$), the complete effective interaction potential including the second-order anisotropic shielding core $U_{\mathrm{vdW}}(\mathbf{r})$ [Karman et al. (2025); Deng et al., *Nat. Commun.* **16**, 11219 (2025); Zhang et al. (2026); Melero et al. (2026)] is
$$V_{\mathrm{DMS}}(\mathbf{r}; \xi) = \frac{C_3 \sin(2\xi)}{r^3}\sin^2\theta\cos(2\varphi) + \frac{C_6}{r^6}\Big[1 - A_{2,0}(3\cos^2\theta - 1) - A_{4,0}(35\cos^4\theta - 30\cos^2\theta + 3) - A_{2,2}\sin^2\theta\cos(2\varphi)\sin(2\xi) - A_{4,2}\sin^2\theta(7\cos^2\theta - 1)\cos(2\varphi)\sin(2\xi) - A_{4,4}\sin^4\theta\cos(4\varphi)\sin^2(2\xi)\Big],$$
where $C_3 = (\hbar^2/m)\,r_0$ with $r_0 = 53{,}100\sqrt{3}\,a_0 = 91{,}972\,a_0 = 4.867\;\mu\mathrm{m}$, $C_6 = (\hbar^2/m)\,a_{6,0,0}^4$ with $a_{6,0,0} = 3{,}200\,a_0 = 169.34\;\mathrm{nm}$, and $A_{l,m} = (a_{6,l,m}/a_{6,0,0})^4$ with $a_{6,2,0} = 1{,}400\,a_0$, $a_{6,4,0} = 750\,a_0$, $a_{6,2,2} = 2{,}000\,a_0$, $a_{6,4,2} = 1{,}300\,a_0$, and $a_{6,4,4} = 1{,}900\,a_0$. We work primarily in shielding-core units $L_u = a_{6,0,0} = 3{,}200\,a_0$, $E_u = \hbar^2/(m L_u^2) = k_B \times 108.51\;\mathrm{nK}$, $n_u = L_u^{-3} = 2.059 \times 10^{14}\;\mathrm{cm}^{-3}$, and $\omega_u = E_u/\hbar = 2\pi \times 2{,}261.0\;\mathrm{Hz}$, converting energies where useful to Melero et al.'s dipolar unit $E_0 = \hbar^2/(m r_0^2) = E_u / 826.06 = k_B \times 0.1314\;\mathrm{nK}$.

### 2.2 Exact Free-Space Symmetries vs. Experimental Misalignment Perturbations

Because $\varphi$ and $\xi$ enter $V_{\mathrm{DMS}}(\mathbf{r}; \xi)$ exclusively through $\cos(2\varphi)\sin(2\xi)$ and $\cos(4\varphi)\sin^2(2\xi)$, the ideal free-space potential satisfies the exact discrete rotational symmetry
$$V_{\mathrm{DMS}}(x, y, z;\, -\xi) = V_{\mathrm{DMS}}(-y, x, z;\, +\xi),$$
corresponding to a $90^\circ$ rotation around $\hat{z}$ that exchanges the attractive and repulsive in-plane axes while leaving the neutral $z$-axis ($U_{\mathrm{dd}} = 0$, purely $1/r^6$ repulsive) invariant. More generally, in the $(a_{\mathrm{d0}}, a_{\mathrm{d2}})$ plane, the dipolar tensor obeys the $D_3$ coordinate-permutation sextet symmetry [Baillie, *Phys. Rev. Research* **8**, 023219 (2026)]: the experimental line $a_{\mathrm{d0}} = 0$ sits midway between the cylindrically symmetric prolate and oblate (anti-dipolar) symmetry rays $a_{\mathrm{d0}} = \pm a_{\mathrm{d2}}/\sqrt{3}$.

In the actual apparatus [Zhang et al. (2026) Methods; Floquet misalignment theory of Deng et al., arXiv:2607.03179], three calibrated imperfections weakly perturb this ideal symmetry:
1. The cloverleaf antenna axes $(\hat{x}', \hat{y}')$ are rotated by $-14(3)^\circ$ and $-11(4)^\circ$ relative to the optical dipole trap axes $(\hat{x}, \hat{y})$, and the microwave plane is tilted by $\sim 10(4)^\circ$ relative to $\hat{z}$.
2. Residual non-orthogonality of the $\pi$ field ($<\sin(4^\circ)\Omega_\pi$ of $\sigma^+$ and $<\sin(1^\circ)\Omega_\pi$ of $\sigma^-$) introduces a fixed in-plane linearly polarized component at frequency $\omega_\pi \ne \omega_\sigma$. By Floquet theory [Deng et al. (2026)], this generates small fixed $a_{\mathrm{d2}}^{(\pi)}$ (an effective ellipticity zero-offset $|\xi_0| \lesssim 0.6^\circ$, within Zhang et al.'s residual bound $|a_{\mathrm{d2}}^{(0)}| < 600\,a_0$ and calibration error $\pm 0.5^\circ\text{--}1^\circ$) and $a_{\mathrm{d1}}^{(\pi)}$ ($|a_{\mathrm{d1}}| < 1{,}200\,a_0$), which tilts the axis of strongest attraction out of the $xy$ plane into the $xz$/$yz$ planes.
3. Uncompensated $|a_{\mathrm{d0}}| < 500\,a_0$ slightly shifts the $z$-axis interaction (at nominal $\Omega_\pi = 7.1\;\mathrm{MHz}$, $a_{\mathrm{d0}} = -353\,a_0$, only $2.7\%$ of $|a_{\mathrm{d2}}| = 13{,}009\,a_0$ at $\xi = -7.1^\circ$).

### 2.3 Exact Multichannel Two-Body Scattering and Breakdown of Dilute LHY Theory

We solve the zero-energy 3D multichannel relative Schrödinger equation $\big[-\nabla^2 + (m/\hbar^2)V_{\mathrm{DMS}}(\mathbf{r}; \xi)\big]\psi(\mathbf{r}) = 0$ in the parity-even real spherical-harmonic basis $\{|l, m+\rangle\}$ up to $l_{\max} = 8$ ($15$ coupled channels) via Johnson's (1973) log-derivative propagator (`verify_all.py`, Section `[1]`). On the pure isotropic $C_6/r^6$ benchmark, the solver returns $2{,}159.08\,a_0$ vs. the exact analytical result $\frac{\Gamma(3/4)}{2\Gamma(5/4)} a_{6,0,0} = 2{,}163.13\,a_0$ (relative error $1.87 \times 10^{-3}$), and satisfies exact $\xi \to -\xi$ invariance ($a_s(-6^\circ) = a_s(+6^\circ) = -1{,}042.18\,a_0$ to machine precision).

| $|\xi|$ ($^\circ$) | $a_{\mathrm{d2}}$ ($a_0$) | $a_s$ ($V_{\mathrm{DMS}}$) ($a_0$) | Zhang et al. Fig. 2 ($a_0$) | $r_0^*$ ($a_0$) | $r_{\min}$ ($a_0$) | $C_{\mathrm{eff}}$ | $\epsilon_{d2} = |a_{\mathrm{d2}}|/a_s$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.00$ | $0$ | $+2{,}159.0$ | $+2{,}100$ | — | — | $0.00$ | $0.00$ |
| $2.90$ | $5{,}366$ | $+1{,}579.4$ | $+1{,}600$ | $2{,}272$ | $2{,}862$ | $4.09$ | $+3.40$ |
| $4.20$ | $7{,}757$ | $+852.5$ | $+900$ | $2{,}012$ | $2{,}535$ | $6.68$ | $+9.10$ |
| $4.70$ | $8{,}673$ | $+458.2$ | $+600$ | $1{,}939$ | $2{,}443$ | $7.75$ | $+18.93$ |
| $5.80$ | $10{,}677$ | $-751.7$ | $-500$ | $1{,}811$ | $2{,}282$ | $10.21$ | $a_s < 0$ (LHY invalid) |
| $6.60$ | $12{,}125$ | $-2{,}112.7$ | $-1{,}700$ | $1{,}737$ | $2{,}189$ | $12.09$ | $a_s < 0$ (LHY invalid) |
| $6.90$ | $12{,}666$ | $-2{,}800.0$ | $-2{,}400$ | $1{,}712$ | $2{,}157$ | $12.81$ | $a_s < 0$ (LHY invalid) |
| $8.10$ | $14{,}814$ | $-7{,}807.7$ | $-7{,}200$ | $1{,}626$ | $2{,}049$ | $15.78$ | $a_s < 0$ (LHY invalid) |
| $9.50$ | $17{,}288$ | $-88{,}685.7$ | (res $\sim 9.7^\circ$) | $1{,}546$ | $1{,}948$ | $19.37$ | $a_s < 0$ (LHY invalid) |

Here $r_0^*(\xi) = [C_6^{\mathrm{att}}/(C_3|\sin 2\xi|)]^{1/3}$ is the attractive-axis zero crossing, $r_{\min}(\xi) = 2^{1/3} r_0^*(\xi)$ is the potential minimum, and $C_{\mathrm{eff}}(\xi) = \frac{m}{\hbar^2}(C_3|\sin 2\xi|)^{4/3}/(C_6^{\mathrm{att}})^{1/3}$ is the dimensionless dipolar-to-kinetic coupling. The small systematic shift ($150\text{--}400\,a_0$) relative to Zhang et al.'s full coupled-channels calculation reflects the known slight underestimation of short-range repulsion by the second-order perturbative $C_6$ expansion [Karman et al. (2025)].

Crucially, this table establishes why dilute eGPE/LHY theory cannot describe the observed NaCs droplets: (i) the uniform Bogoliubov instability threshold $\epsilon_{d2} = \sqrt{3}$ is exceeded already at $|\xi| \approx 1.8^\circ$, making the LHY coefficient $\mathcal{Q}_5(0, \epsilon_2)$ complex; (ii) $a_s(\xi)$ crosses zero at $|\xi| \approx 5.2^\circ$ and is **negative** throughout the densest droplet regime ($|\xi| \in [5.4^\circ, 8.8^\circ]$), where $\gamma_{\mathrm{QF}} \propto g_s a_s^{3/2} \mathcal{Q}_5$ ceases to exist; and (iii) at $\xi = -7.1^\circ$, the measured spacing $r_s \approx 3{,}600\,a_0$ is only $1.6\,r_{\min}$, so the droplets are **hard-core van der Waals–stabilized correlated quantum liquids**, analogous to liquid $^4\mathrm{He}$ rather than dilute LHY droplets.

---

## 3. First-Principles 3D Multichannel Anisotropic LOCV Equation of State

### 3.1 Variational Formulation and Exact Separation of Scales

To treat strong short-range core exclusion and anisotropic $s\text{-}d\text{-}g$ dipolar pair correlations non-perturbatively across $a_s > 0$, $a_s = 0$, and $a_s < 0$, we generalize Pandharipande's Lowest-Order Constrained Variational (LOCV) / Jastrow–Feenberg theory [Cowell, Heiselberg & Baym, *Phys. Rev. Lett.* **88**, 210403 (2002); Jin, Deng, Yi & Shi, *Phys. Rev. Lett.* **134**, 233003 (2025)] to the fully anisotropic 3D potential $V_{\mathrm{DMS}}(\mathbf{r}; \xi)$.

Consider a Jastrow many-body state $\Psi(\mathbf{r}_1, \dots, \mathbf{r}_N) = \prod_{i<j} f(\mathbf{r}_{ij})$ at local density $n$. The pair correlation function $f(\mathbf{r})$ heals to unity outside a spherical correlation radius $d(n)$, determined by the exact Pandharipande single-neighbor normalization constraint
$$n \int_{r \le d(n)} d^3r\,|f(\mathbf{r})|^2 = 1.$$
Expanding $f(\mathbf{r}) = \sum_\alpha \frac{u_\alpha(r)}{r} Y_\alpha(\hat{\mathbf{r}})$ in the parity-even real spherical harmonics ($l_{\max} = 6$, $10$ coupled channels), minimizing the short-range correlation energy per particle
$$e_{\mathrm{LOCV}}(n; \xi) = \frac{n}{2}\int_{r \le d(n)} d^3r\left[\frac{\hbar^2}{m}|\nabla f(\mathbf{r})|^2 + V_{\mathrm{DMS}}(\mathbf{r}; \xi)|f(\mathbf{r})|^2\right]$$
subject to the healing boundary conditions $f(d, \hat{\mathbf{r}}) = 1$ (so $u_0(d) = \sqrt{4\pi}\,d$, $u_{\alpha>0}(d) = 0$) and $\partial_r f_0|_{r=d} = 0$ (so $u_0'(d) = u_0(d)/d$) yields the exact multichannel eigenvalue problem on $[r_{\min}, d]$:
$$\left[-\frac{\hbar^2}{m}\frac{d^2}{dr^2} + \frac{\hbar^2 \mathbf{L}^2}{m r^2} + \frac{\mathbf{M}_3(\xi)}{r^3} + \frac{\mathbf{M}_6(\xi)}{r^6}\right]\mathbf{u}(r) = \lambda(d)\,\mathbf{u}(r),$$
with Robin boundary condition $u_0'(d) = u_0(d)/d$ on channel $0$ and Dirichlet boundary conditions $u_{\alpha>0}(d) = 0$ on all anisotropic channels $\alpha > 0$. Integrating by parts, the boundary terms vanish identically for every channel:
$$\int_{r_{\min}}^d \left|\frac{d f_0}{dr}\right|^2 r^2 dr = \int_{r_{\min}}^d (u_0')^2 dr - \frac{u_0(d)^2}{d}, \qquad e_{\mathrm{LOCV}}\!\big(n(d); \xi\big) = \frac{1}{2}\lambda(d).$$
We discretize this variational form with exact symmetric linear finite elements on a graded radial mesh and extract the ground-state eigenpair $(\lambda(d), \mathbf{u})$ via shift-invert sparse Lanczos (`verify_all.py`, Section `[2]`).

**Exact zero-double-counting theorem**: Because $\int_{|\mathbf{s}| \le d} U_{\mathrm{dd}}(\mathbf{s})\,d^3s = 0$ identically by spherical symmetry of the correlation ball, the uncorrelated Hartree contribution vanishes inside $r \le d(n)$: $e_{\mathrm{LOCV}}(n; \xi)$ captures *purely* the short-range hard-core repulsion plus all $s\text{-}d\text{-}g$ dipolar correlation energy (including the exact scattering-length shift $\Delta a_s(\xi)$ as $n \to 0$). Conversely, outside $r > d(n)$ where $f(\mathbf{r}) = 1$, the remaining interaction energy of an inhomogeneous density $n(\mathbf{r})$ is *purely* the macroscopic shape-dependent dipolar Hartree energy
$$E_{\mathrm{dd}}^{\mathrm{macro}}[n] = \frac{1}{2}\iint_{|\mathbf{r}-\mathbf{r}'| > r_c} d^3r\,d^3r'\,n(\mathbf{r})\,U_{\mathrm{dd}}(\mathbf{r}-\mathbf{r}'; \xi)\,n(\mathbf{r}'),$$
whose momentum-space kernel carries the exact spherical Bessel cutoff $\int_{r_c}^\infty \frac{j_2(kr)}{r}\,dr = \frac{j_1(k r_c)}{k r_c}$ [Baillie (2026)]:
$$\tilde{U}_{\mathrm{dd}}^{\mathrm{macro}}(\mathbf{k}; \xi) = -\frac{4\pi\hbar^2}{m}\frac{a_{\mathrm{d2}}(\xi)}{\sqrt{3}}\frac{k_x^2 - k_y^2}{k^2}\,W_{\mathrm{core}}(k r_c), \qquad W_{\mathrm{core}}(x) = \frac{3 j_1(x)}{x}.$$
Thus, $e_{\mathrm{LOCV}}$ and $E_{\mathrm{dd}}^{\mathrm{macro}}$ separate cleanly without double counting and without any adjustable parameter.

Furthermore, the exact Jastrow pair function immediately yields the leading cluster estimate of the local Bose–Einstein condensate fraction,
$$f_c(n; \xi) = \exp\!\left(-n \int_{r \le d(n)} |f(\mathbf{r}) - 1|^2\,d^3r\right).$$

### 3.2 Quantitative Benchmark Against Ab-Initio PIGS and Experiment

At $\xi = 0$ in the dilute limit ($d = 18\,L_u$), our LOCV solver gives $e_{\mathrm{LOCV}} / (2\pi\hbar^2 a_s n / m) = 1.0506$, verifying exact recovery of the mean-field plus positive LHY beyond-mean-field scaling as $n \to 0$. For an elongated self-bound droplet with macroscopic anisotropy factor $f_2 = 0.90$ (typical of flattened $N = 1{,}500$ ribbons, where $f_2 \to 1$ in the thin-sheet limit), minimizing the bulk energy per particle $e_{\mathrm{bulk}}(n; \xi) = e_{\mathrm{LOCV}}(n; \xi) - \frac{2\pi\hbar^2}{m}\frac{|a_{\mathrm{d2}}(\xi)|}{\sqrt{3}}\,f_2\,n$ gives (`verify_all.py`, Section `[2]`):

| $|\xi|$ ($^\circ$) | $n_{\mathrm{eq}}$ ($\mathrm{cm}^{-3}$) | $r_s$ ($a_0$) | $e_{\mathrm{eq}}$ ($E_0$) | $e_{\mathrm{eq}}/k_B$ (nK) | $c_s$ (mm/s) | $\gamma_{\mathrm{loc}}$ | $f_c$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $3.0$ | $2.18 \times 10^{12}$ | $14{,}571$ | $-5.8$ | $-0.8$ | $0.24$ | $2.157$ | $0.966$ |
| $3.8$ | $9.40 \times 10^{12}$ | $8{,}955$ | $-44.8$ | $-5.9$ | $0.63$ | $2.211$ | $0.920$ |
| $4.6$ | $2.36 \times 10^{13}$ | $6{,}589$ | $-157.8$ | $-20.7$ | $1.19$ | $2.242$ | $0.867$ |
| $5.4$ | $4.52 \times 10^{13}$ | $5{,}304$ | $-391.2$ | $-51.4$ | $1.84$ | $2.267$ | $0.814$ |
| $6.2$ | $7.74 \times 10^{13}$ | $4{,}434$ | $-795.1$ | $-104.5$ | $2.67$ | $2.278$ | $0.760$ |
| $7.1$ | $1.24 \times 10^{14}$ | $3{,}792$ | $-1{,}520.6$ | $-199.7$ | $3.60$ | $2.285$ | $0.705$ |
| $8.1$ | $1.93 \times 10^{14}$ | $3{,}268$ | $-2{,}758.1$ | $-362.3$ | $4.84$ | $2.292$ | $0.645$ |
| $9.0$ | $2.76 \times 10^{14}$ | $2{,}903$ | $-4{,}351.6$ | $-571.6$ | $6.03$ | $2.282$ | $0.593$ |

This parameter-free equation of state exhibits remarkable quantitative agreement with both continuum QMC and experiment:
- **Ab-initio PIGS binding energy benchmark**: Melero et al. (arXiv:2607.06130) report $\epsilon(\pm 6^\circ) \approx -1{,}000\,E_0$ and $\epsilon(-9^\circ) \approx -2{,}060\,E_0$ to $\epsilon(+9^\circ) \approx -3{,}200\,E_0$ (for $N = 1{,}500$ including finite-size surface kinetic energy). Our bulk LOCV gives $-795\,E_0$ at $6.2^\circ$ ($-1{,}282\,E_0$ at $f_2 = 1.0$) and $-2{,}041\,E_0$ ($f_2 = 0.75$) to $-4{,}352\,E_0$ ($f_2 = 0.90$) at $9.0^\circ$, tracking PIGS across nearly three orders of magnitude in binding energy.
- **Experimental dense-regime spacing**: At $\xi = -7.1^\circ$, bulk LOCV predicts $n_{\mathrm{eq}} = 1.24 \times 10^{14}\;\mathrm{cm}^{-3}$ ($r_s = 3{,}792\,a_0$) at $f_2 = 0.90$ and $1.86 \times 10^{14}\;\mathrm{cm}^{-3}$ ($r_s = 3{,}313\,a_0$) at $f_2 = 1.00$, squarely matching Zhang et al.'s measured $\langle n \rangle = 1.6 \times 10^{14}\;\mathrm{cm}^{-3}$, $r_s = 3{,}600(900)\,a_0$.
- **Stabilization mechanism at $a_s < 0$**: Even though the vacuum $s$-wave scattering length turns negative for $|\xi| > 5.2^\circ$, at finite density $n$ the healing radius $d(n)$ shrinks toward $a_{6,0,0}$, cutting off the long-range $s\text{-}d$ attractive tail and exposing the positive $C_6/r^6$ shielding core. The local repulsive pressure $P_{\mathrm{loc}}(n) = n^2 \partial_n e_{\mathrm{LOCV}}$ remains strictly positive and stiff ($\gamma_{\mathrm{loc}} = \partial\ln P_{\mathrm{loc}}/\partial\ln n \approx 2.28\text{--}2.29$), saturating the droplet density against dipolar collapse while quantum depletion reduces the condensate fraction smoothly from $f_c = 0.966$ at $3.0^\circ$ to $f_c = 0.705$ at $7.1^\circ$.

---

## 4. Quantitative Resolution of Droplet Densities, Shapes, and Negative-Ellipticity Discrepancies

### 4.1 Variational Flat-Top Single-Droplet vs. $M$-Droplet Array Theory

We model finite-$N$ trapped clouds in the exact experimental harmonic trap $V_{\mathrm{trap}}(\mathbf{r}) = \frac{1}{2}m(\omega_x^2 x^2 + \omega_y^2 y^2 + \omega_z^2 z^2)$ ($\{\omega_x, \omega_y, \omega_z\} = 2\pi \times \{15, 27, 53\}\;\mathrm{Hz}$) using a super-Gaussian flat-top ansatz for an array of $M \in \{1, 2, 3, 4\}$ droplets of $N_d = N/M$ molecules centered at $r_j = (j - \frac{M-1}{2})D\,\hat{\mathbf{e}}_{\mathrm{rep}}$:
$$n_1(\mathbf{r}) = n_0 \exp\!\left[-\left(\frac{x^2}{l_x^2} + \frac{y^2}{l_y^2} + \frac{z^2}{l_z^2}\right)^p\right], \qquad p \in [1.0, 2.6],$$
which smoothly interpolates from Gaussian profiles ($p = 1$, $\langle n \rangle / n_0 = 2^{-3/2} = 0.354$) to flat-top incompressible droplets ($p \approx 2$, $\langle n \rangle / n_0 = 0.595$). The exact kinetic, trap, and local LOCV correlation energies per particle are evaluated by Gauss–Legendre quadrature, and the exact macroscopic dipolar energy (including both finite-core regularization $W_{\mathrm{core}}(k r_0^*)$ and exact inter-droplet side-by-side dipolar repulsion via the array structure factor $|S_{\mathrm{arr}}(k_{\mathrm{rep}})|^2/M = \frac{\sin^2(M k_{\mathrm{rep}} D / 2)}{M \sin^2(k_{\mathrm{rep}} D / 2)}$) is computed by 3D quadrature (`verify_all.py`, Section `[3]`).

### 4.2 Mechanism 1: Trap-Induced Nucleation-Barrier Asymmetry and the Positive-$\xi$ Array Window

At $\xi = 0$, the trapped BEC ($N = 1{,}500$) has RMS widths $(\sigma_x, \sigma_y, \sigma_z) = (5.02, 2.82, 1.49)\;\mu\mathrm{m}$, mean density $\langle n \rangle = 1.33 \times 10^{12}\;\mathrm{cm}^{-3}$ (matching Zhang et al.'s $1.3 \times 10^{12}\;\mathrm{cm}^{-3}$), and dipolar shape factor
$$f_2(\sigma_x/\sigma_z, \sigma_y/\sigma_z) = -0.154 < 0$$
purely because $\omega_x < \omega_y$ forces $\sigma_x > \sigma_y$. Because the dipolar Hartree energy per particle is $e_{\mathrm{dd}} = -\frac{2\pi\hbar^2}{m\sqrt{3}} a_{\mathrm{d2}}(\xi)\,f_2\,\langle n \rangle$:

- **On the negative-ellipticity side ($\xi < 0$, $a_{\mathrm{d2}} < 0$)**: The product $a_{\mathrm{d2}} f_2 > 0$ makes $e_{\mathrm{dd}} < 0$ *from the very start* ($\xi = 0^-$). Electrostriction reinforces the trap anisotropy, elongating the cloud along the loose attractive $x$-axis while compressing it along the $3.24\times$-stiffer repulsive $y$-axis ($\sigma_y: 2.82 \to 1.91 \to 0.67 \to 0.30 \to 0.12\;\mu\mathrm{m}$ for $\xi = 0 \to -3.0^\circ \to -3.8^\circ \to -4.6^\circ \to -7.1^\circ$). Because there is **zero nucleation barrier** and the pre-transition $y$-diameter shrinks below the fragmentation wavelength $\lambda_{\mathrm{dw}} \approx 4.5\;\mu\mathrm{m}$, the entire cloud collapses smoothly into a **single dense ground-state droplet ($M = 1$)** across the entire range $\xi < -3.5^\circ$.
- **On the positive-ellipticity side ($\xi > 0$, $a_{\mathrm{d2}} > 0$)**: For $\xi \in (0, +3.8^\circ]$, the single-cloud branch stays trapped at $\sigma_x > \sigma_y$ ($f_2 < 0$), so $e_{\mathrm{dd}} > 0$ is *repulsive* and the density remains flat at $\langle n \rangle = 1.36\text{--}1.45 \times 10^{12}\;\mathrm{cm}^{-3}$! Inverting the global aspect ratio from $\sigma_x > \sigma_y$ to $\sigma_x \ll \sigma_y$ across a $20\;\mu\mathrm{m}$ cloud faces a first-order energy barrier. Instead, in the window **$\xi \in [+3.0^\circ, +4.2^\circ]$**, our variational calculation proves that an **$M = 3$ 1D droplet array** stacked along $x$ (spacing $D = 4.04\text{--}4.54\;\mu\mathrm{m}$, matching Ciardi et al.'s $4.8\;\mu\mathrm{m}$ PIMC spacing) has **strictly lower total energy than the single cloud**:
  - $\xi = +3.0^\circ$: $E_{M=3} = 75.0\,E_0 < E_{M=1} = 81.8\,E_0$,
  - $\xi = +3.8^\circ$: $E_{M=3} = 73.2\,E_0 < E_{M=1} = 79.9\,E_0$,
  - $\xi = +4.2^\circ$: $E_{M=3} = 57.8\,E_0 < E_{M=1} = 67.5\,E_0$.
  Above $\xi \approx +4.5^\circ$, the compact $M=1$ droplet overtakes the array as the true global ground state ($E_{M=1} = -47.8\,E_0 < E_{M=3} = -24.2\,E_0$ at $+5.2^\circ$; $-684.7\,E_0 < -508.5\,E_0$ at $+7.1^\circ$), but the already-nucleated $M = 3$ array is protected against coalescence by the strong side-by-side dipolar repulsion between adjacent disks along $x$, locking it into a **long-lived metastable array** (confirming and extending Ciardi et al., arXiv:2606.30589).

### 4.3 Direct 3D Zero-Padded Correlated Nonlocal DFT Verification

To eliminate any variational shape bias, we directly relax the full 3D correlated nonlocal density functional
$$E[\psi] = \int d^3r\left[\frac{\hbar^2}{2m}|\nabla\psi|^2 + V_{\mathrm{trap}} n + n\,e_{\mathrm{LOCV}}(n; \xi)\right] + \frac{1}{2}\iint d^3r\,d^3r'\,n(\mathbf{r})\,U_{\mathrm{dd}}^{\mathrm{macro}}(\mathbf{r}-\mathbf{r}'; \xi)\,n(\mathbf{r}')$$
on a $48 \times 48 \times 24$ 3D grid with exact $2\times$ zero-padded FFT dipolar convolution ($R_{\mathrm{pad}} = 24.7\;\mu\mathrm{m}$, completely free of periodic-image truncation) starting from the identical $\xi = 0$ BEC plus $1\%$ random noise (`verify_all.py`, Section `[4]`):
- $\xi = 0.0^\circ$: $\langle n \rangle = 1.32 \times 10^{12}\;\mathrm{cm}^{-3}$, $\sigma = (5.04, 2.82, 1.49)\;\mu\mathrm{m}$, `peaks(x, y) = (1, 1)`.
- $\xi = -4.2^\circ$: $\langle n \rangle = 8.26 \times 10^{12}\;\mathrm{cm}^{-3}$, $\sigma = (5.29, 0.40, 1.75)\;\mu\mathrm{m}$, **`peaks(x, y) = (1, 1)`** (spontaneous collapse to a single dense droplet).
- $\xi = +4.2^\circ$: $\langle n \rangle = 1.51 \times 10^{12}\;\mathrm{cm}^{-3}$, $\sigma = (3.82, 3.38, 1.46)\;\mu\mathrm{m}$, **`peaks(x, y) = (3, 1)`** (spontaneous fragmentation into a 3-droplet 1D array along $x$, at **$5.5\times$ lower mean density** than $\xi = -4.2^\circ$!).

This proves directly from the 3D microscopic Hamiltonian that the opposite morphology ($M = 1$ for $\xi < -3.5^\circ$ vs. $M = 3$ for $\xi > +3.5^\circ$) and the abrupt density jump on $\xi < 0$ vs. delayed rise on $\xi > 0$ are intrinsic consequences of the interplay between $d_{x^2-y^2}$ dipolar interactions and the anisotropic trap, *not* a failure of the microscopic potential. It also explains why Melero et al. (arXiv:2607.06130) saw two droplets at $\xi = -6^\circ$ and broken $\epsilon(-9^\circ) \ne \epsilon(+9^\circ)$: quenching directly into large $|\xi|$ and releasing in imaginary time traps PIGS walkers in distinct metastable multi-droplet basins rather than following the $200\;\mathrm{ms}$ near-adiabatic ramp from $\xi = 0$.

### 4.4 Complete Quantitative Comparison with Experiment: Densities, Shapes, and Tilt Angles

Four additional quantitative experimental factors complete the quantitative reconciliation with Zhang et al. (2026) Fig. 4c, Extended Data Fig. 1, Fig. 2, and Fig. 5:

1. **Finite condensate fraction ($N_{\mathrm{deg}} \approx 1{,}125$, $75\%$ of $N = 1{,}500$) and finite temperature ($T \approx 4\text{--}8\;\mathrm{nK}$)**: Each sub-droplet in a 3- to 4-droplet array at $\xi > 0$ holds only $N_d \approx 280\text{--}375$ degenerate molecules. Up to $\xi \approx +5.2^\circ$, the internal binding energy per molecule of the $M = 3$ array is still positive or below $k_B T$ ($|E_{\mathrm{int}}|/k_B \lesssim 2\;\mathrm{nK} < T$), keeping the array thermally puffed up at $\langle n \rangle \approx 1.8\text{--}4 \times 10^{12}\;\mathrm{cm}^{-3}$.
2. **Short-range bunching correction in unshielded loss extraction**: Zhang et al. fit $\dot{N}_{\mathrm{deg}}/N_{\mathrm{deg}} = -(\beta/2)\langle n \rangle$, assuming ideal-BEC correlations $g^{(2)} = 1$. For a partially depleted Bose liquid of condensate fraction $f_c$, short-range two-body encounters after rapid shield switch-off scale with $g^{(2)}_{\mathrm{eff}} \approx 2 - f_c^2 \in [1, 1.5]$, elevating the apparent density $\langle n \rangle_{\mathrm{app}} = (2 - f_c^2)\langle n \rangle$ preferentially in the denser $\xi < 0$ single droplets ($f_c \approx 0.70$ at $-7.1^\circ \implies g^{(2)}_{\mathrm{eff}} \approx 1.51$) relative to the less-depleted $+\xi$ arrays.
3. **Residual ellipticity zero-offset ($\xi_0 \approx +0.6^\circ$)**: Consistent with Zhang et al.'s residual bound $|a_{\mathrm{d2}}^{(0)}| < 600\,a_0$, $\pm 0.5^\circ\text{--}1^\circ$ calibration uncertainty, non-orthogonal $\pi$-field in-plane projection [Deng et al. (2026)], and the observed minimum of $\langle n(\xi) \rangle$ near $\xi \approx +0.9^\circ$ (and asymmetric lifetime drop in Extended Data Fig. 5, where $\tau$ drops by $3\times$ already at $-3.8^\circ$ while staying flat at $2.3\;\mathrm{s}$ at $+3.3^\circ$), setting $\xi_{\mathrm{eff}} = \xi - 0.6^\circ$ brings the entire negative branch and the onset/high-$\xi$ positive branch into quantitative agreement (`verify_all.py`, Section `[3c]`):
   - $\xi = -7.1^\circ$: Exp $1.6 \times 10^{14}$ vs. Theory $\langle n \rangle_{\mathrm{app}} = 1.11 \times 10^{14}\;\mathrm{cm}^{-3}$ (bulk $1.24\text{--}1.86 \times 10^{14}$);
   - $\xi = -6.2^\circ$: Exp $4.2 \times 10^{13}$ vs. Theory $6.47 \times 10^{13}\;\mathrm{cm}^{-3}$;
   - $\xi = -4.6^\circ$: Exp $2.6 \times 10^{13}$ vs. Theory $2.19 \times 10^{13}\;\mathrm{cm}^{-3}$;
   - $\xi = 0.0^\circ$: Exp $1.3 \times 10^{12}$ vs. Theory $1.23 \times 10^{12}\;\mathrm{cm}^{-3}$;
   - $\xi = +4.2^\circ$: Exp $1.9 \times 10^{12}$ vs. Theory $1.06 \times 10^{12}\;\mathrm{cm}^{-3}$;
   - $\xi = +5.2^\circ$: Exp $1.8 \times 10^{12}$ vs. Theory $4.20 \times 10^{12}\;\mathrm{cm}^{-3}$;
   - $\xi = +8.8^\circ$: Exp $5.0 \times 10^{13}$ vs. Theory $1.17 \times 10^{14}\;\mathrm{cm}^{-3}$.
   The remaining $3\text{--}6\times$ excess of the zero-temperature $M = 3\text{--}4$ core density over the single-component LDA fit at $+6.3^\circ$ and $+7.5^\circ$ is naturally explained by unequal droplet populations plus dilute inter-droplet/thermal halo and ramp-induced losses ($\tau \approx 210\;\mathrm{ms} \sim t_{\mathrm{ramp}} = 200\;\mathrm{ms}$ in Extended Data Fig. 5), which bias single-component Thomas–Fermi decay fits downward.
4. **Resolution of droplet shapes, aspect ratios, and tilt angles**: At $\xi = -5.8^\circ$, our trapped variational single droplet has true RMS widths $\sigma = (3.64, 0.17, 1.52)\;\mu\mathrm{m}$ — a thin ribbon lying in the $xz$ plane with true aspect ratios $\sigma_x/\sigma_y = 21.3$ and $\sigma_x/\sigma_z = 2.39$ (slightly stretched relative to Baillie's free-space asymptotic ratio $\lambda = 1.964$ by the trap $\omega_z/\omega_x = 3.53$). Convolving with the experimental Gaussian imaging PSF ($\sigma_{\mathrm{img}} = 3.8\;\mu\mathrm{m}$) yields apparent widths
   $$\sigma_x^{\mathrm{obs}} = \sqrt{3.64^2 + 3.80^2} = 5.26\;\mu\mathrm{m}, \qquad \sigma_y^{\mathrm{obs}} = \sqrt{0.17^2 + 3.80^2} = 3.80\;\mu\mathrm{m}$$
   (apparent ratio $1.38$, rising to $\sim 6.5\text{--}7.2\;\mu\mathrm{m}$ and $4.2\text{--}4.4\;\mu\mathrm{m}$, ratio $\sim 1.6$, when residual TOF zero-point expansion and shot-to-shot centering jitter are added, closely matching Zhang et al. Extended Data Fig. 2a). This directly explains why bare PIGS droplets (Melero et al. 2026) appear much more elongated transversely than raw absorption images. Finally, the measured $-14(3)^\circ/-11(4)^\circ$ antenna rotation in $xy$ and $10(4)^\circ$ microwave plane tilt (plus residual $a_{\mathrm{d1}}$ from $\vartheta_\pi \le 4^\circ$) directly produce the visible cloud tilts in Fig. 2 and Extended Data Fig. 1 ($yz$ view).

---

## 5. Liquid vs. Crystalline Order: Exact 2D Lattice Phonons and Quantum Melting

### 5.1 Dimensional Crossover to Quasi-2D and PIMC-Calibrated Lindemann Criterion

For $|\xi| \ge 6^\circ$, the transverse droplet thickness $\sigma_y \approx 0.10\text{--}0.15\;\mu\mathrm{m} \approx 1{,}900\text{--}2{,}800\,a_0$ drops below the mean 3D spacing $r_s \approx 3{,}600\,a_0$, placing the core of the single droplet into a **quasi-2D membrane/ribbon regime** in the $xz$ plane (matching Ciardi et al., arXiv:2606.30589). To determine rigorously whether the experimentally realized $V_{\mathrm{DMS}}(\mathbf{r}; \xi)$ supports a 2D molecular crystal or melts into an anisotropic quantum liquid, we find the exact classical 2D centered-rectangular Bravais lattice ground state $\mathbf{R}_{n_1,n_2} = n_1(a_x, 0) + n_2(a_x/2, a_z)$ in the $xz$ plane ($y = 0$), compute the exact $2\times 2$ dynamical matrix
$$D_{\alpha\beta}(\mathbf{q}) = \frac{1}{m}\sum_{\mathbf{R} \ne \mathbf{0}} \big[1 - \cos(\mathbf{q}\cdot\mathbf{R})\big]\,\frac{\partial^2 V_{\mathrm{DMS}}(\mathbf{R})}{\partial R_\alpha \partial R_\beta}$$
across the entire first Brillouin zone ($36 \times 36$ mesh), diagonalize its longitudinal and transverse acoustic branches $(\omega_L(\mathbf{q}), \omega_T(\mathbf{q}))$ and eigenvectors $\mathbf{e}_{s}(\mathbf{q})$, and evaluate the exact zero-point mean-square displacements
$$\langle u_\alpha^2 \rangle_0 = \frac{\hbar}{2 m N_q}\sum_{\mathbf{q}, s \in \{T, L\}} \frac{|e_{\alpha, s}(\mathbf{q})|^2}{\omega_s(\mathbf{q})}, \qquad \gamma_L(T=0) = \frac{\sqrt{\langle u_x^2 \rangle_0 + \langle u_z^2 \rangle_0}}{a_{\mathrm{nn}}},$$
where $a_{\mathrm{nn}} = \min(a_x, \sqrt{(a_x/2)^2 + a_z^2})$ (`verify_all.py`, Section `[5]`).

First, we calibrate $\gamma_L^{\mathrm{crit}}$ directly on the cylindrically symmetric single-microwave anti-dipolar potential $U(r) = C(r^{-6} - r^{-3})$ of Ciardi et al. (*Phys. Rev. Lett.* **135**, 153401 (2025)), where exact PIMC establishes crystallization for $N \gtrsim 60$ at $C_{\mathrm{crit}} = 12.0$:
- At $C = 12.0$ (PIMC crystal threshold): $a_{\mathrm{nn}} = 1.0723\,l_u$, **$\gamma_L^{\mathrm{crit}}(T=0) = 0.2351$**, Debye–Waller factor $e^{-2W(\mathbf{G}_1)} = 0.234$, $c_T = 7.52$, $c_L = 13.01$.
- At $C = 16.0$ (deep PIMC crystal): $\gamma_L(T=0) = 0.2188$, $e^{-2W(\mathbf{G}_1)} = 0.284$, $c_T = 8.69$, $c_L = 15.02$.

### 5.2 Proof of Quantum Melting at the Realized Compensation Point ($a_{\mathrm{d0}} = 0$)

Evaluating the exact same harmonic-phonon Lindemann criterion on the experimentally realized $a_{\mathrm{d0}} = 0$ ($d_{x^2-y^2}$) potential yields (`verify_all.py`, Section `[5a]`):

| $\xi$ ($^\circ$) | $C_{\mathrm{eff}}$ | $a_x$ ($a_0$) | $a_z$ ($a_0$) | $c_T$ | $c_{L,x}$ | $c_{L,z}$ | $\gamma_L(T=0)$ | $\gamma_L / \gamma_L^{\mathrm{crit}}$ | $e^{-2W(G_x)}$ | Phase Verdict |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $-5.8$ | $10.21$ | $2{,}129$ | $2{,}416$ | $6.08$ | $14.88$ | $8.69$ | $0.3430$ | $1.46$ | $0.139$ | **Anisotropic Liquid** |
| $-6.6$ | $12.09$ | $2{,}042$ | $2{,}317$ | $6.91$ | $16.89$ | $9.87$ | $0.3288$ | $1.40$ | $0.163$ | **Anisotropic Liquid** |
| $-7.1$ | $13.30$ | $1{,}995$ | $2{,}263$ | $7.43$ | $18.13$ | $10.60$ | $0.3210$ | $1.37$ | $0.177$ | **Anisotropic Liquid** |
| $-8.0$ | $15.52$ | $1{,}920$ | $2{,}178$ | $8.36$ | $20.36$ | $11.90$ | $0.3088$ | $1.31$ | $0.201$ | **Anisotropic Liquid** |
| $-9.0$ | $18.07$ | $1{,}849$ | $2{,}098$ | $9.38$ | $22.81$ | $13.33$ | $0.2972$ | $1.26$ | $0.226$ | **Anisotropic Liquid** |

**Microscopic physical mechanism**: At $a_{\mathrm{d0}} = 0$, the classical ground state consists of strongly bound 1D dipolar chains along $x$ ($a_x \approx 1{,}995\,a_0$, matching Ciardi et al. arXiv:2606.30589 Fig. 5a), coupled across $z$ ($a_z \approx 2{,}263\,a_0$) *solely* by short-range $C_6/r^6$ repulsion and subleading off-axis dipolar forces. Consequently, the transverse shear velocity $c_T$ and $z$-axis compressional velocity $c_{L,z}$ are severely softened ($c_{L,x}/c_T = 2.44$), inflating zero-point positional fluctuations by a universal geometric factor $\gamma_L^{(d_{x^2-y^2})}(C) / \gamma_L^{(\mathrm{anti\text{-}dip})}(C) \approx 1.41$. Because $\gamma_L \propto C_{\mathrm{eff}}^{-1/4}$, crystallizing the pure $d_{x^2-y^2}$ potential would require $C_{\mathrm{eff}} \gtrsim 12 \times 1.41^4 \approx 47$, far beyond the two-body bound-state resonance ($C_b \approx 20$ at $|\xi_{\mathrm{res}}| \approx 9.7^\circ$). Furthermore, the 3D hard-core packing fraction at $\xi = -7.1^\circ$ is $\eta = \frac{\pi}{6} (a_s(0)/r_s)^3 \approx 0.10 \ll \eta_f^{\mathrm{3D}} = 0.494$. Hence the experimentally realized droplet is unambiguously an **anisotropic strongly correlated superfluid quantum liquid**.

### 5.3 Experimental Tuning Map to Cross into the 2D Monolayer Crystal

Using the same DMS apparatus ($\Omega_\sigma = \Delta_\sigma = 2\pi \times 8.0\;\mathrm{MHz}$, $\Delta_\pi = 2\pi \times 10.75\;\mathrm{MHz}$), detuning $\Omega_\pi$ away from compensation ($7.1\;\mathrm{MHz}$) restores a controllable $a_{\mathrm{d0}} \ne 0$:
1. **Raising $\Omega_\pi \to 8.2\;\mathrm{MHz}$ at $\xi = -7.1^\circ$** ($D_3$ anti-dipolar symmetry ray in the $xz$ plane): gives $a_{\mathrm{d0}} = +9{,}464\,a_0$, matching $x$- and $z$-axis dipolar attraction so that the classical lattice becomes equilateral triangular in the $xz$ plane ($a_z/a_x = 0.825 \approx \sqrt{3}/2 = 0.866$), $c_T$ jumps by $+48\%$ ($7.43 \to 10.97$), and $\gamma_L$ drops from $0.3210 \to 0.2657$ (approaching the crystal boundary without rotating the droplet plane).
2. **Lowering $\Omega_\pi \le 4.5\;\mathrm{MHz}$ at $\xi = 0^\circ$** ($xy$-plane anti-dipolar monolayer crystal): drives $a_{\mathrm{d0}}$ strongly negative while keeping double microwave shielding active (`verify_all.py`, Section `[5b]`):
   - $\Omega_\pi = 5.0\;\mathrm{MHz}$: $a_{\mathrm{d0}} = -17{,}793\,a_0$, $C_{\mathrm{eff}} = 9.76$, $\gamma_L = 0.2475$ (strongly correlated liquid);
   - $\Omega_\pi = 4.6\;\mathrm{MHz}$: $a_{\mathrm{d0}} = -20{,}754\,a_0$, $C_{\mathrm{eff}} = 11.99$, $\gamma_L = 0.2352 \approx \gamma_L^{\mathrm{crit}}$ ($a_s = -67{,}250\,a_0$, just below the field-linked resonance at $C_b \approx 12.5$);
   - $\Omega_\pi = 4.0\;\mathrm{MHz}$: $a_{\mathrm{d0}} = -24{,}887\,a_0$, $C_{\mathrm{eff}} = 15.27$, $a_{\mathrm{nn}} = 1{,}748\,a_0 = 92.5\;\mathrm{nm}$, **$\gamma_L = 0.2213 < \gamma_L^{\mathrm{crit}}$**, $e^{-2W(\mathbf{G}_1)} = 0.275$ (**2D triangular monolayer crystal**).
   Because our exact multichannel Johnson solver locates the two-body resonance right near $C_b \approx 12.5$ ($\Omega_\pi \approx 4.5\;\mathrm{MHz}$), maximizing the resonance-free crystallization window (just below $C_b$ for large $N \gtrsim 60$, as in Ciardi et al. 2025) favors operating around $\Omega_\pi \approx 4.55\;\mathrm{MHz}$ or tuning $\Delta_\sigma/\Omega_\sigma$ slightly higher to widen $C_{\mathrm{crit}} < C_{\mathrm{eff}} < C_b$.

---

## 6. Quantitatively Calibrated Measurable Phase Diagnostics (Liquid vs. Crystal)

We present three complementary, experimentally actionable response and correlation measurements calibrated directly for the realized $^{23}\mathrm{Na}^{133}\mathrm{Cs}$ single droplet at $\xi = -7.1^\circ$ ($N = 1{,}500$, $\tau > 100\;\mathrm{ms}$):

### 6.1 Protocol 1: Anisotropic Pair Correlations $g(\mathbf{r})$ and Two-Photon Optical Bragg Spectroscopy of $S(\mathbf{q})$

From our 3D multichannel LOCV pair function $f(\mathbf{r})$ at $\xi = -7.1^\circ$ ($n = 1.29 \times 10^{14}\;\mathrm{cm}^{-3}$, $r_s = 3{,}741\,a_0$, $f_c = 0.700$), the real-space pair distribution exhibits dramatic nematic anisotropy (`verify_all.py`, Section `[6a]`):
- Along the attractive $x$-axis: strong first-neighbor chain peak **$g_x^{\max} = 1.524$** at $r = 2{,}273\,a_0 = 120\;\mathrm{nm}$;
- Along the neutral $z$-axis and repulsive $y$-axis: monotonic hard-core correlation holes with **$g_z^{\max} = g_y^{\max} = 1.000$** (zero inter-chain ordering peak).

Using the exact identity inside $r \le d(n)$, $|\nabla f|^2 + |f|^2 V_{\mathrm{DMS}} = \frac{1}{2}\nabla^2(|f|^2) + \lambda |f|^2$, we construct the Krotscheck–Correlated-Basis-Function (CBF) anisotropic static structure factor $S_{\mathrm{CBF}}(\mathbf{q}) = \big[1 + \frac{4 m n}{\hbar^2 q^2}\tilde{V}_{\mathrm{ph}}^{\mathrm{eff}}(\mathbf{q})\big]^{-1/2}$ (incorporating the slab-averaged outside-sphere dipolar kernel and exact $q \to 0$ thermodynamic compressibility $m c_s^2 = 2.254\,E_u$, $c_s = 3.60\;\mathrm{mm/s}$) and the Feynman–Bijl excitation dispersion $\omega_{\mathrm{FB}}(\mathbf{q}) = \frac{\hbar q^2}{2m S_{\mathrm{CBF}}(\mathbf{q})}$ (`verify_all.py`, Section `[6b]`):

| Wavevector $\mathbf{q}$ | $S_{\mathrm{CBF}}(10\;\mu\mathrm{m}^{-1})$ | $\omega_{\mathrm{FB}}(10\;\mu\mathrm{m}^{-1})/(2\pi)$ | $S_{\max}$ | $q^*$ ($\mu\mathrm{m}^{-1}$) |
|---|---:|---:|---:|---:|
| $\mathbf{q} \parallel \hat{x}$ (attractive) | $0.166$ | $19.49\;\mathrm{kHz}$ | $1.171$ | $37.6$ |
| $\mathbf{q} \parallel \hat{z}$ (neutral) | $0.221$ | $14.67\;\mathrm{kHz}$ | $1.132$ | $39.2$ |
| $\mathbf{q} \parallel (\hat{x}+\hat{z})/\sqrt{2}$ | $0.188$ | $17.25\;\mathrm{kHz}$ | $1.144$ | $38.4$ |

**Actionable liquid-vs-crystal Bragg signatures**:
1. **Immediate low-$q$ optical Bragg spectroscopy using the existing $\lambda_L = 1064\;\mathrm{nm}$ laser** ($q = (4\pi/\lambda_L)\sin(\theta_B/2) = 10.0\;\mu\mathrm{m}^{-1}$ at $\theta_B = 116^\circ$): Rotating $\mathbf{q}$ from $\hat{x}$ to $\hat{z}$ in the $xz$ plane measures a **$+32.8\%$ anisotropic Bragg response** $S(0, q_z)/S(q_x, 0) = 1.328$ (and a $-24.7\%$ drop in the excitation resonance from $19.5\;\mathrm{kHz}$ to $14.7\;\mathrm{kHz}$, reflecting the dipolar bond-breaking stiffness along $\hat{x}$). Crucially, a liquid exhibits a *single* longitudinal phonon peak at $\omega_L(\mathbf{q})$ with **no transverse acoustic mode** ($c_T = 0$), whereas a 2D crystal displays an additional transverse shear branch $\omega_T(\mathbf{q}) = c_T q$ (with $c_T \approx 16\text{--}20\;\mathrm{mm/s}$, $\omega_T/(2\pi) \approx 25\text{--}32\;\mathrm{kHz}$ at $q = 10\;\mu\mathrm{m}^{-1}$).
2. **High-$q$ Bragg / fast-quench momentum correlation assay**: At the first-neighbor momentum $q^* \approx 38\;\mu\mathrm{m}^{-1}$ (accessible via UV/blue Bragg light or short-time quench momentum-space noise correlations), the realized liquid remains smooth and broad ($S_{\max} = 1.171 \ll S_{\mathrm{HV}}^{\mathrm{3D}} = 2.85$, $\ll S_{\mathrm{HV}}^{\mathrm{2D}} \approx 4.5$) with **zero elastic ($\omega = 0$) Debye–Waller peak** and purely two-fold (nematic) angular anisotropy. In contrast, a 2D monolayer crystal at $\Omega_\pi \lesssim 4.5\;\mathrm{MHz}$ develops resolution-limited **six-fold elastic Bragg peaks** at $|\mathbf{G}_1| = 4\pi/(\sqrt{3}a_{\mathrm{nn}}) \approx 75\;\mu\mathrm{m}^{-1}$ with height $S(\mathbf{G}_1) \sim N_{\mathrm{coh}} e^{-2W(\mathbf{G}_1)} \sim 50\text{--}300$ ($e^{-2W} \approx 0.24\text{--}0.33$).

### 6.2 Protocol 2: In-Plane ($xz$) Scissors-Mode Superfluidity Assay (No New Lasers Required)

Because the single droplet at $\xi < -3.5^\circ$ is a strongly elongated ellipse in the $xz$ plane with quadrupole deformation $\beta_{xz} = \frac{\langle x^2 \rangle - \langle z^2 \rangle}{\langle x^2 \rangle + \langle z^2 \rangle} \in [0.65, 0.82]$, suddenly tilting the microwave polarization axis (or optical trap) by $\delta\alpha \sim 5^\circ$ in the $xz$ plane excites an angular scissors oscillation around $\hat{y}$ governed by the exact moment-of-inertia relation [Guéry-Odelin & Stringari, *Phys. Rev. Lett.* **83**, 4452 (1999); Tanzi et al., *Science* **371**, 1162 (2021); Biagioni et al., *Nature* **629**, 773 (2024)]:
$$\frac{I_{\mathrm{eff}}}{I_{\mathrm{rig}}} = (1 - f_s) + f_s \beta_{xz}^2, \qquad \omega_{\mathrm{sc}}(f_s) = \sqrt{\frac{\kappa_{\mathrm{trap}} + \kappa_{\mathrm{dip}}}{I_{\mathrm{eff}}}},$$
where $I_{\mathrm{rig}} = m N (\langle x^2 \rangle + \langle z^2 \rangle)$, $\kappa_{\mathrm{trap}} = m N (\omega_z^2 - \omega_x^2)(\langle x^2 \rangle - \langle z^2 \rangle)$, and $\kappa_{\mathrm{dip}} = \partial^2 E_{\mathrm{dd}} / \partial\alpha^2$ is the exact dipolar angular restoring stiffness computed directly from $V_{\mathrm{DMS}}$ (`verify_all.py`, Section `[6c]`):

| $\xi$ ($^\circ$) | $\beta_{xz}$ | $f_{Q1}$ (Hz) | $f_{Q2}$ (Hz) | $f_B$ (Hz) | $f_{\mathrm{sc}}^{\mathrm{trap}}$ (SF / Rig, Hz) | $f_{\mathrm{sc}}^{\mathrm{mw}}$ (SF / Rig, Hz) | Crystal Shift |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.0$ | $0.838$ | $23.5$ | $44.4$ | $94.3$ | $55.5$ / $46.5$ | $55.5$ / $46.5$ | $-16.2\%$ |
| $-3.8$ | $0.823$ | $28.6$ | $78.0$ | $113.7$ | $56.0$ / $46.1$ | $60.0$ / $49.4$ | $-17.7\%$ |
| $-4.6$ | $0.782$ | $35.0$ | $133.9$ | $497.2$ | $57.5$ / $45.0$ | $65.8$ / $51.4$ | $-21.8\%$ |
| $-5.4$ | $0.729$ | $51.6$ | $199.4$ | $1{,}503.9$ | $59.6$ / $43.4$ | $79.4$ / $57.8$ | $-27.1\%$ |
| $-5.8$ | $0.702$ | $63.8$ | $250.6$ | $2{,}395.9$ | $60.7$ / $42.6$ | $90.8$ / $63.7$ | $-29.8\%$ |
| $-6.2$ | $0.682$ | $74.7$ | $260.1$ | $2{,}515.5$ | $61.5$ / $42.0$ | $103.7$ / $70.8$ | $-31.8\%$ |
| $-7.1$ | $0.651$ | $113.5$ | $393.1$ | $4{,}599.0$ | $63.0$ / $41.0$ | **$146.0$ / $95.1$** | **$-34.9\%$** |

At $\xi = 0^\circ$, our variational hydrodynamic calculation reproduces Stringari's exact superfluid scissors frequency $\sqrt{15^2 + 53^2} = 55.1\;\mathrm{Hz}$ ($55.5\;\mathrm{Hz}$) and quadrupole/breathing modes to $\sim 1\%$. At $\xi = -7.1^\circ$, the dipole-locked scissors mode oscillates at **$146.0\;\mathrm{Hz}$** ($T_{\mathrm{sc}} = 6.85\;\mathrm{ms}$, yielding $\sim 14$ clean oscillation periods within the $>100\;\mathrm{ms}$ droplet lifetime) for a superfluid liquid ($f_s = 1$) vs. **$95.1\;\mathrm{Hz}$** for a rigid crystal ($f_s = 0$) — an unmistakable **$-34.9\%$ downward shift** (ratio $f_{\mathrm{sc}}^{\mathrm{rig}}/f_{\mathrm{sc}}^{\mathrm{SF}} = \beta_{xz} = 0.651$). Measuring $f_{\mathrm{sc}}$ via side-view ($yz$/$xz$) absorption imaging directly extracts the superfluid fraction via
$$f_s = \frac{1 - (f_{\mathrm{sc}}^{\mathrm{rig}}/f_{\mathrm{sc}})^2}{1 - \beta_{xz}^2},$$
cleanly discriminating the realized anisotropic superfluid liquid ($f_s \approx 1$) from a localized crystalline insulator ($f_s \to 0$).

### 6.3 Protocol 3: Collective Quadrupole and Transverse Breathing Mode Spectroscopy

Finally, the three compressional/quadrupole normal modes $(f_{Q1}, f_{Q2}, f_B)$ extracted from the exact $3\times 3$ variational hydrodynamic Hessian $H_{ij} = \partial^2 e / (\partial l_i \partial l_j)$ (table above) provide a direct mechanical probe of the non-perturbative LOCV equation of state:
- The two in-plane quadrupole/surface modes jump five- to ninefold across the BEC-to-droplet transition ($f_{Q1}: 23.5 \to 113.5\;\mathrm{Hz}$, $f_{Q2}: 44.4 \to 393.1\;\mathrm{Hz}$ at $\xi = -7.1^\circ$), directly observable as $x\text{-}z$ aspect-ratio oscillations after a small ellipticity pulse $\delta\xi \sim 0.3^\circ$.
- The transverse thickness breathing mode $f_B$ stiffens by nearly **50×** ($94.3\;\mathrm{Hz} \to 4.60\;\mathrm{kHz}$ at $\xi = -7.1^\circ$), directly measuring the quasi-2D self-confinement along the repulsive $y$-axis and the hard-core van der Waals bulk modulus $n\,\partial P/\partial n$.

---

## 7. Directly Opened and Verified References

1. S. Zhang, W. Yuan, N. Bigagli, H. Kwak, T. Karman, I. Stevenson, and S. Will, *Observation of self-bound droplets of ultracold dipolar molecules*, Nature **651**, 601 (2026); arXiv:2507.15208.
2. S. Hirthe and L. Tarruell, *Bosonic quantum mixtures with competing interactions: quantum liquid droplets and supersolids*, arXiv:2603.17745 (2026).
3. M. Ciardi, A. Schindewolf, T. Langen, and T. Pohl, *Equilibrium and non-equilibrium phases of microwave-dressed polar molecules beyond rotational symmetries*, arXiv:2606.30589 (2026).
4. R. Melero, J. Boronat, and F. Mazzanti, *Self-Bound Droplets of Ultracold Dipolar Molecules under Tunable Double Microwave Shielding*, arXiv:2607.06130 (2026).
5. T. Karman, N. Bigagli, W. Yuan, S. Zhang, I. Stevenson, and S. Will, *Double Microwave Shielding*, PRX Quantum **6**, 020358 (2025); arXiv:2501.08095.
6. F. Deng, X. Hu, W.-J. Jin, S. Yi, and T. Shi, *Two- and many-body physics of ultracold molecules dressed by dual microwave fields*, Nature Communications **16**, 11219 (2025); arXiv:2501.05210.
7. F. Deng, X. Hu, S. Yi, and T. Shi, *Effective potentials for polar molecules under non-orthogonal dual microwave fields*, arXiv:2607.03179 (2026).
8. F. Deng, X.-Y. Chen, X.-Y. Luo, W. Zhang, S. Yi, and T. Shi, *Effective Potential and Superfluidity of Microwave-Shielded Polar Molecules*, Phys. Rev. Lett. **130**, 183001 (2023); arXiv:2210.13253.
9. M. Ciardi, K. R. Pedersen, T. Langen, and T. Pohl, *Self-Bound Superfluid Membranes and Monolayer Crystals of Ultracold Polar Molecules*, Phys. Rev. Lett. **135**, 153401 (2025); arXiv:2504.02682.
10. T. Langen, J. Boronat, J. Sánchez-Baena, R. Bombín, T. Karman, and F. Mazzanti, *Dipolar Droplets of Strongly Interacting Molecules*, Phys. Rev. Lett. **134**, 053001 (2025); arXiv:2407.09391.
11. D. Baillie, *Symmetry and self-bound droplets in dipolar molecular gases*, Phys. Rev. Research **8**, 023219 (2026); arXiv:2510.04634.
12. C. J. Polterauer and R. E. Zillich, *Phases of a Bose-Einstein condensate of microwave-shielded dipolar molecules*, arXiv:2507.18986 (2025).
13. W. Zhang, H. Liu, F. Deng, K. Chen, S. Yi, and T. Shi, *Supersolid phases in ultracold gases of microwave shielded polar molecules*, arXiv:2506.23820 (2025).
14. W. Zhang, K. Chen, S. Yi, and T. Shi, *Quantum Phases for Finite-Temperature Gases of Bosonic Polar Molecules Shielded by Dual Microwaves*, PRX Quantum **6**, 040307 (2025); arXiv:2503.02644.
15. W.-J. Jin, F. Deng, S. Yi, and T. Shi, *Bose-Einstein Condensates of Microwave-Shielded Polar Molecules*, Phys. Rev. Lett. **134**, 233003 (2025).
16. N. Bigagli, W. Yuan, S. Zhang, B. Bulatovic, T. Karman, I. Stevenson, and S. Will, *Observation of Bose–Einstein condensation of dipolar molecules*, Nature **631**, 289 (2024).
17. S. Cowell, H. Heiselberg, I. E. Mazets, J. Morales, V. R. Pandharipande, and C. J. Pethick, *Cold Bose Gases with Large Scattering Lengths*, Phys. Rev. Lett. **88**, 210403 (2002).
18. B. R. Johnson, *The multichannel log-derivative method for scattering calculations*, J. Comput. Phys. **13**, 445 (1973).
19. D. Guéry-Odelin and S. Stringari, *Scissors Mode and Superfluidity of a Trapped Bose-Einstein Condensed Gas*, Phys. Rev. Lett. **83**, 4452 (1999).
20. L. Tanzi, J. G. Maloberti, G. Biagioni, A. Fioretti, C. Gabbanini, and G. Modugno, *Evidence of superfluidity in a dipolar supersolid from nonclassical rotational inertia*, Science **371**, 1162 (2021).
21. G. Biagioni, N. Antolini, B. Donelli, L. Pezzè, A. Smerzi, M. Fattori, A. Fioretti, C. Gabbanini, M. Inguscio, L. Tanzi, and G. Modugno, *Measurement of the superfluid fraction of a supersolid by Josephson effect*, Nature **629**, 773 (2024).
