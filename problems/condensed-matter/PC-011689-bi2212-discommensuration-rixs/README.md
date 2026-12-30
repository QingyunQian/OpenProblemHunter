# PC-011689 · Charge-order wavevectors, discommensurations, and RIXS phonon anomalies in underdoped Bi-2212

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-011689) · **Complete analytical and multi-scale numerical resolution**

We resolve the open paradox posed by H. Lu *et al.* (Phys. Rev. B **106**, 155109 (2022), `arXiv:2210.10201`, pp. 5–6): how locally commensurate $4a_0$ ($Q_0 = 0.25$ r.l.u.) unidirectional charge-order domains observed by SI-STM [Mesaros *et al.*, PNAS **113**, 12661 (2016)] coexist with a doping-dependent incommensurate quasi-elastic diffraction peak $Q_{\mathrm{CO}}(p) > 0.25$ r.l.u. locking to $0.25$ r.l.u. at $p_c \in [0.13, 0.16]$, while finite-energy Cu $L_3$-edge RIXS bond-stretching ($\sim 60\text{–}70\,\mathrm{meV}$) phonon softening and Fano intensity anomalies track the incommensurate wavevector $Q_{\mathrm{CO}}(p)$ rather than staying pinned at $0.25$ r.l.u. [Chaix *et al.*, Nature Physics **13**, 952 (2017); Lee *et al.*, Nature Physics **17**, 53 (2021); Lu *et al.*, PRB **106**, 155109 (2022); Scott *et al.*, `arXiv:2301.08415` (2023)].

## Key Findings

1. **Exact Renewal Static Structure Factor & Pokrovsky–Talapov Lock-In (Theorem 1):**
   - A closed-form Laplace-renewal formula for the static structure factor $S_{\mathrm{stat}}(q)$ of locally $4a_0$ domains separated by stochastic $\pm\pi/2$ discommensurations unifies the memoryless Poisson limit (Lorentzian shifted by $(\lambda_+ - \lambda_-)\sin\theta_0$) and the periodic sharp-staircase limit (where $|c_0|^2 = 8/\pi^2 = 81.06\%$ of the static weight sits at $Q_{\mathrm{CO}}$ and **identically $0\%$** sits at $Q_0 = 0.25$).
   - The Pokrovsky–Talapov lock-in criterion $\delta_c^{\mathrm{PT}} = \frac{4}{\pi}\sqrt{V_4/K} = \frac{1}{\pi\ell_s}$ reproduces the observed lock-in at $p_c \in [0.13, 0.16]$ while explaining why vanishing phase stiffness $K(p)$ near the charge-order QCP proliferates unbiased $\pm\pi/2$ phase disorder ($\lambda_+ = \lambda_-$) that drives $\zeta/\lambda < 1$ without shifting $Q_{\mathrm{CO}}$ away from $0.25$ r.l.u.

2. **Exact Breakdown of the Naive Local-Patch Picture & Four Dynamical Theorems (Theorems 2A–2D):**
   - **Why the naive argument fails (Theorem 2A):** Finite-energy charge excitations stay centered at $Q_0 = 0.25$ r.l.u. **if and only if** domain walls are opaque / dynamically disconnected ($K_{\mathrm{wall}} = 0$, erasing inter-domain phase coherence via $|e^{i\phi_\alpha}|^2 = 1$) **and** the bare dynamical misfit vanishes ($\delta_0 = 0$, Model **M1**).
   - **Reflectionless $n=1$ Lamé Soliton-Lattice Spectrum (Theorem 2B):** Physical McMillan–sine-Gordon discommensurations are exact $n=1$ Pöschl–Teller / Lamé potentials with **identically zero reflection ($R(k) \equiv 0$, $T(k) \equiv 1$)** for all propagating phasons. Consequently, the acoustic soliton-lattice phason cone carries its spectral weight at **$Q_{\mathrm{CO}}(p)$** with strictly vanishing $Q_0$-weight ($|M_0(Q_0)|^2 = 2.98\times 10^{-27}$), while the anti-periodic $\mathrm{cn}(u|m)$ optical band edge produces a sharp falsifiable **topological umklapp mirror mode at $2Q_0 - Q_{\mathrm{CO}}$** ($\approx 0.20$ r.l.u. at UD45).
   - **Exact Disordered Phase-Slip Dynamical Convolution & Wall-Transmission Crossover (Theorem 2C):** For a continuous 1D phase-coupled chain with random $\pi/2$ discommensurations, the exact dynamical susceptibility is a momentum convolution of the bare propagator with the static phase-slip spectrum $\chi_{\rho\rho}(q,\omega) = \int \frac{dk}{2\pi} S_{\mathrm{stat}}(q-k)\chi_{\mathrm{bare}}(k,\omega)$, shifting the finite-energy peak directly to $Q_{\mathrm{CO}}$. Sweeping $K_{\mathrm{wall}}/K$ from $0$ to $1$ on identical random-slip chains moves the RIXS softening minimum smoothly from $0.2500$ (M1) to $0.3047$ r.l.u. (M2a, matching $Q_{\mathrm{CO}} = 0.3048$).
   - **Chiral Amplitudon–Phason Lifshitz Shift Inside a Single $4a_0$ Domain (Theorem 2D):** In the full complex McMillan–Pokrovsky–Talapov–fluctuation (MPT-FL) field theory, the covariant kinetic gradient produces an off-diagonal chiral coupling $-2i\kappa\delta_0 k$ yielding an exact closed-form asymmetric susceptibility anchored at $Q^*(p) \approx Q_{\mathrm{CO}}(p)$ even inside a strictly commensurate $4a_0$ domain (verified to $1.12 \times 10^{-19}$).

3. **Exact Non-Diagonal Matrix Dyson + RIXS Fano Interference Across All 7 Bi-2212 Dopings (Theorem 3):**
   - Keeping full $q \neq q'$ umklapp and disorder momentum mixing via the exact positive-semidefinite $2N\times 2N$ Schur complement produces resolution-convolved ($\text{FWHM} = 37\,\mathrm{meV}$) RIXS bond-stretching phonon softening tracking $Q_{\mathrm{CO}}(p)$, non-monotonic integrated intensity peaking at $Q_A(p) > Q_{\mathrm{CO}}(p)$, clear separation from bare IXS/INS phonon self-energies, the superconducting-state softening dome $\Delta E_{\mathrm{SC}}(p)$ peaking near $p_c$ matching all 7 samples of Lu *et al.* (2022) Fig. 5, and the thermal $20\,\mathrm{K} \to 240\,\mathrm{K}$ crossover toward $0.25$ r.l.u. of Chaix *et al.* (2017).

4. **2D Mesaros STM Demodulation, Azimuthal Ring Softening, Microscopic Bi-2212 BdG Check & Discriminating M1 vs. M2 vs. M3 (Theorem 4):**
   - 2D $64\times 32$ MPT-FL relaxation ($\|\nabla F\|_\infty \le 2.7\times 10^{-7}$) analyzed with the exact Mesaros *et al.* (2016) Gaussian-filtered demodulation confirms simultaneous strong local 4-fold phase-locking ($\langle\cos 4\phi\rangle = +0.18 \to +0.99$) and global $Q_{\mathrm{CO}}(p)$ tracking.
   - Extending the 2D continuum to a Brazovskii ring perturbed by weak 4-fold lattice anisotropy ($\omega_{\mathrm{anis}} < \omega_{\mathrm{ph}}$) and $d$-form-factor electron-phonon coupling reproduces the quasi-circular azimuthal softening of Scott *et al.* (2023) ($q_{\mathrm{soft}} = 0.280\text{–}0.285$ r.l.u. across $\phi = 0^\circ\text{–}35^\circ$, flat at $45^\circ$).
   - An independent real-space 2D Bi-2212 tight-binding BdG supercell (6-parameter Eschrig–Norman dispersion, $L_x = 20\,a_0$, four $\pi/2$ discommensurations, $Q_{\mathrm{CO}} = 0.300$ r.l.u.) confirms microscopically that itinerant electrons open their CDW gap and Landau-damping dip at $Q_{\mathrm{CO}} = 0.300$ ($3.73\times$ dip and $2.03\times$ RPA peak relative to $0.250$), obey the exact McMillan umklapp selection rule ($|\Pi_0(0.30,0.25)| = 2.16\times 10^{-15}$ vs. $|\Pi_0(0.30,0.10)| = 0.0828$), and exhibit strong near-QCP $d$-wave SC damping suppression.
   - **Sharp falsifiable discrimination:** M1 is ruled out; bulk coupled discommensurations (**M2**) and surface-only $4a_0$ lock-in (**M3**) are cleanly separated by the $2Q_0 - Q_{\mathrm{CO}}$ optical band-edge mirror mode, the $Q_{\mathrm{CO}} - 4\bar{\delta}$ bulk umklapp satellite, and the thermal $Q_{\mathrm{CO}}(T) \to 0.25$ crossover.

## Contents

- [proof.md](proof.md) — Complete analytical derivations (Theorems 1–4), quantitative comparisons with published Bi-2212 STM & RIXS data, and falsifiable discriminants between Models M1, M2, and M3.
- [src/mpt_fl_engine.cpp](src/mpt_fl_engine.cpp) — Compiled C++17 nonlinear solver ($O(N)$ cyclic $2\times 2$ block-tridiagonal Woodbury damped Newton for 1D MPT-FL and scale-normalized L-BFGS for 2D).
- [verify_all.py](verify_all.py) — Standalone 5-suite verification harness (auto-compiles `src/mpt_fl_engine.cpp` and runs all analytical, 1D/2D field-theoretic, and microscopic tight-binding BdG checks).
- [verification_output.txt](verification_output.txt) — Complete unedited stdout output from `verify_all.py`.
- [log.md](log.md) — Chronological research, literature extraction, algorithmic debugging, and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory exported directly from the solver transcript.
- [SHA256SUMS](SHA256SUMS) — SHA-256 checksums for all tracked files.

## Reproduction

Requirements: Python 3.10+ with `numpy` and `scipy`, and a C++17 compiler (`g++`).

```bash
shasum -a 256 -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify_all.py
```

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
