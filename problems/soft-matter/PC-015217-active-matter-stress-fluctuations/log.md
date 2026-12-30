# Research and Verification Log — PC-015217

## 1. Literature Review (Direct Source Inspection)

All primary references were downloaded and inspected verbatim before designing simulations:
- **arXiv:1908.01081** (Ruscher & Rottler): Extracted exact 2D $C^2$-smoothed binary Lennard-Jones parameters ($\rho = 1.0206$, $N_L/N_S = (1+\sqrt{5})/4$, $\sigma_{LL}=2\sin(\pi/5)$, $\sigma_{LS}=1$, $\sigma_{SS}=2\sin(\pi/10)$, $\varepsilon_{LL}=\varepsilon_{SS}=0.5$, $\varepsilon_{LS}=1$) and passive AQS benchmark ($P(|\Delta\sigma_0|) \sim |\Delta\sigma_0|^{-2.5}$, lower cutoff $\sim L^{-1.2}$).
- **arXiv:2101.10688** (Korchinski, Ruscher & Rottler, PRE 104, 034603): Verified finite-size scaling of patch stress increments in 2D FEM EPM ($P(\delta x) \sim \delta x^{-2.0}$ with $\delta x_c \sim L^{-1.9}$ for single events vs steepened tail and $\Delta x_c \sim L^{-(d-d_f)} \sim L^{-1.13}$ with $d_f \approx 0.95$ for extended avalanches).
- **arXiv:2012.01195** (Mandal & Sollich) and **arXiv:2212.09836** (Keta et al., Soft Matter 19, 3871): Extracted exact Activity-Driven Dynamics (ADD) protocol in the zero-net-force COM frame, tilted potential $U_{\mathrm{eff}} = U_{\mathrm{int}} - \sum_i \mathbf{f}_i^{\mathrm{act}}\cdot\mathbf{r}_i$, avalanche statistics, dynamic facilitation, and finite-size decay of yielding force $f^*(N)$.
- **arXiv:2009.07706** (Morse et al.), **arXiv:2411.10793** (Ghosh, Sollich & Nandi), **arXiv:2512.00523** (Wiese, Ferrero & Levis), and **arXiv:2512.03252** (Ghaznavi, Rossi, Zamponi & Manning): Verified existing active-glass EPM assumptions (randomized yielding angles, scalar stress variables) and the reported observation in arXiv:2512.03252 that individual active plastic events appeared poorly fit by a standard Eshelby kernel.

## 2. Analytical Derivations and Numerical Verification

1. **Exact 2D Active Continuum Elastic Multipole Expansion (Theorem 1)**:
   - Derived exact monopole cancellation ($\Delta\mathbf{F} = \mathbf{0}$) for fixed-propulsion avalanches and proved that particle advection carrying fixed active body forces generates a non-symmetric dipole $\Delta M_{\alpha\beta}^{\mathrm{act}} = \sum_i f_{i,\alpha}^{\mathrm{act}} u_{i,\beta}$ with nonzero chiral torque monopole $\tau_{\mathrm{act}} = \sum_i (\mathbf{u}_i\times\mathbf{f}_i^{\mathrm{act}})_z$.
   - Derived the exact $SO(2)$-covariant complex far-field shear-stress propagator combining Eshelby shear ($\mathcal{M}_2^* e^{4i\theta}$), isotropic dilation ($M_0 e^{2i\theta}$), and active torque ($\frac{i}{2}\tau_{\mathrm{act}} e^{2i\theta}$), noting that $\tau_{\mathrm{act}}$ remains unscreened as $K/\mu \to \infty$.
   - Independently verified all 8 Cartesian components against a $256\times 256$ periodic 2D FFT Navier–Cauchy solver ($R^2 \in [0.9991, 0.99999]$).
2. **Exact Two-Regime Convolution Theorem for $P(|\delta\sigma|)$ (Theorem 2)**:
   - Derived the three-regime scaling of $P(|\delta\sigma|)$ when convolving the nodal-line $1/r^2$ Eshelby single-event density with power-law extended avalanches ($P(S)\sim S^{-\tau}$, $S_c \sim L^{d_f}$, core exclusion $\ell(S)\sim S^{1/d_f}$), obtaining $s_* \sim L^{-(2-d_f)}$, intermediate slope $\sim \tau$, and steepened upper tail $\gamma_{\mathrm{eff}} = 2 + \frac{d_f(2-\tau)}{2-d_f}$.
   - Verified directly with 4-size periodic Eshelby Monte Carlo ($M \in \{7, 11, 15, 21\}$).

## 3. Model Calibration, Algorithmic Fixes, and Failed Attempts

- **Attempt 1 (Hertzian & Harmonic soft disks at $\phi=0.94$)**: Initial calibrations showed $f_0 = 0.002$ (Hertzian) and $f_0 = 0.008$ (Harmonic) exceeded $f^*$, while Harmonic disks exhibited $C^1$ stiffness discontinuities and rattlers. **Resolution**: Adopted the Ruscher–Rottler 2D $C^2$-smoothed binary Lennard-Jones glass ($\rho = 1.0206$), which has zero rattlers, smooth $C^2$ Hessian, and direct one-to-one comparability with arXiv:1908.01081.
- **Attempt 2 (L-BFGS and Secant CG minimizers)**: L-BFGS Armijo line search stalled near machine-precision energy floor ($\mathrm{ulp}(E) \sim 5\times 10^{-13}$ at $E \approx -2500$); Secant CG was slower than Verlet-list FIRE 2.0. An initial FIRE time-step cap `dt_max = 0.065` exceeded the Euler stability bound $2/\sqrt{k_{\max}} \approx 0.058$, causing oscillations. **Resolution**: Reduced `dt_max = 0.038` with overdamped saddle descent, achieving 100% convergence to $\max_i |\mathbf{F}_i| < 10^{-10}$.
- **Attempt 3 (6-level saddle-node bisection)**: Placing the pre-event bracket directly on the saddle-node ($\lambda_{\min} \to 0$) induced severe critical slowing down ($> 10^4$ FIRE steps per avalanche). **Resolution**: Replaced bisection with **exact same-force / same-strain back-projection** (relaxing the post-avalanche state under the exact pre-step active forces or strain), eliminating driving-step elastic background to $10^{-10}$ with $92.1\%\text{--}100\%$ acceptance and a $\sim 20\times$ speedup.
- **Attempt 4 (WCA $\rho=1.18$ control at $f_0=0.75$)**: Measured $G_{\mathrm{WCA}} = 76.8$ ($7\times$ stiffer than binary LJ $G = 10.9$), so $f_0 = 0.75$ remained far below yielding ($0$ avalanches). Instead of retuning an uncalibrated WCA $f_0$, we devoted compute to completing a full 4-size binary-LJ ADD-ABP series ($N=512, 1024, 2048, 4096$), two activity controls ($f_0=0.52, 0.85$), a Gaussian ADD-AOUP control ($N=1024$), and a high-statistics 3-size matched passive AQS series ($N=512, 1024, 2048$; 1,026 AQS avalanches, 118,638 kicks).
- **Statistical confounder caught during core-force regression**: On variable-size plastic cores (`n_plastic` spanning $10\text{--}500$), normalizing $\mathbf{F}_{\mathrm{core}}$ by $n_{\mathrm{plastic}}$ still induces a spurious $n_{\mathrm{plastic}}^{-1/2}$ correlation ($r \approx +0.4\text{--}+0.6$) with tensor-averaged $|\Delta\boldsymbol{\sigma}_{\mathrm{rel}}|$. **Resolution**: Evaluated all core regressions on both the exact plastic core and an unbiased fixed-radius $R=3d$ disk ($\approx 29$ particles independent of avalanche size), proving that true net-force correlation is zero ($r = -0.09\text{ to }+0.01$) while pre-event stress correlation remains overwhelmingly significant ($r = +0.57\text{--}+0.66, p \le 10^{-17}$).
- **Unconnected vs connected AQS correlation check**: Separated raw $C_{\delta\sigma}^{\mathrm{raw}}(r)$ from mean-subtracted $C_{\delta\sigma}^{\mathrm{conn}}(r)$, proving that the system-spanning lag-1 correlation in passive AQS ($+0.073\text{--}+0.215$) is driven by the macroscopic negative stress drop $\langle\delta\sigma_{xy}\rangle < 0$ and globally locked orientations ($\langle\cos 2\Delta\alpha\rangle = +0.30\text{--}+0.53$), whereas active ADD/AOUP has $\langle\delta\sigma_{xy}\rangle = 0$, $\langle\cos 2\Delta\alpha\rangle \approx 0$, and strong short-range unsigned facilitation ($C_{|\delta\sigma|}(0) = +0.064\text{--}+0.110$).

## 4. Production Runs and Final Independent Verification

- Executed full production and control sweeps (3,176 avalanches, 396,000+ patch kicks, 2,127 periodic patch maps) and compiled cross-size FSS, correlation, multipole, and core-dependence tables reported in `proof.md`.
- Packaged and executed `verify_all.py` (embedding the portable C++17+OpenMP engine alongside Checks 1–3) cleanly from scratch, capturing stdout in `verification_output.txt`.
- Generated full redacted session trajectory directly from the live session transcript (`trace/session_trajectory_redacted.jsonl`), built `SHA256SUMS`, and passed zero-leak and repository CI checks (`scripts/check_repo.py`).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13719#issuecomment-8205998124) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/eec95253ad5c0742355453d1aec6253d32dfdb2a/problems/soft-matter/PC-015217-active-matter-stress-fluctuations). The review identified mathematical coupling, omitted runs and an inconsistent exponent comparison. The new executable checks a variance-sensitive null and the correct image of the exponent rectangle.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
