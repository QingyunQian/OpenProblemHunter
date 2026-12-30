# PC-014946: Resonance Assignment for Intermediate-Field Collisions of CaOH in Level $d$

## Overview

This directory contains a complete, self-contained resolution of OpenRSI Physics Commons problem **PC-014946** (*"Resonance assignment for intermediate-field collisions of CaOH in level $d$"*, field: `atomic_molecular`), posed by Vilas *et al.* (`arXiv:2505.09592`).

For identical bosonic $\mathrm{CaOH}(\tilde{X}^2\Sigma^+(010), N=1)$ molecules colliding in level $d_3 = (J=1/2^+, F=0, m_F=0)$ under the experimental $1064\,\mathrm{nm}$ $\hat X$-polarized ODT ($U_0/k_B = 4.5\,\mathrm{mK}$, $B=0\,\mathrm{G}$), we establish **four theorems** backed by a compiled C++17/OpenMP Manolopoulos (1986) close-coupling scattering engine and Johnson (1978) multichannel $Q$-space bound-state solver:

1. **Theorem 1 (Threshold-Crossing Map & Selection Rules):** Complete classification of all 96 hyperfine pair crossings with $d_3+d_3$ below $250\,\mathrm{V/cm}$ (`b+e`: $23.1\text{--}31.0$, `b+f`: $34.4\text{--}41.4$, `c+e`: $36.7\text{--}45.3$ & $179.3\text{--}193.5$, `c+f`: $48.1\text{--}65.3$ & $116.9\text{--}138.2\,\mathrm{V/cm}$), $+11.5\,\mathrm{V/cm}$ ODT shift, and the first-order vs. second-order dipolar coupling hierarchy.
2. **Theorem 2 (Adiabatic Potentials, $Q$-Space Bound States, & Causal Ablations):** Complete separation of **universal open-channel near-threshold dipolar relaxation** (Region I peak at $35\,\mathrm{V/cm}$: $98.8\%$ in open $P$-space, $97.5\text{--}99.9\%$ short-range invariant; Feature III-A at $125\,\mathrm{V/cm}$: $99.0\%$ open-channel $d_3+d_3 \to c+f$) from **three resolved closed-channel Feshbach resonances** supported by long-range field-linked dipolar tetramers ($\langle R\rangle \approx 265\text{--}540\,a_0$, $P(R>150\,a_0) = 0.91\text{--}0.98$):
   - **III-B** ($141.4\,\mathrm{V/cm}$ at $100\,\mu\mathrm{K}$; $131.7\,\mathrm{V/cm}$ at $10\,\mu\mathrm{K}$): pure $c+f$ (`c2+f2` $56\text{--}62\%$, `c4+f3` $17\text{--}30\%$).
   - **IV-A** ($189.7\,\mathrm{V/cm}$, peak $191.0\,\mathrm{V/cm}$ at $100\,\mu\mathrm{K}$; $184.0\,\mathrm{V/cm}$ at $10\,\mu\mathrm{K}$): hybridized $c+e$ ($61.6\%$, `c4+e3` $51\%$) + $c+f$ ($23.8\%$).
   - **IV-B** ($196.0\,\mathrm{V/cm}$ at $100\,\mu\mathrm{K}$; $189.4\,\mathrm{V/cm}$ at $10\,\mu\mathrm{K}$, global Region IV $k_{\rm SR}$ spike): hybridized $c+e$ ($67.3\%$, `c1+e4` $48\%$, `c2+e1` $13\%$) + $c+f$ ($9.0\%$).
3. **Theorem 3 (Complex $S$-Matrix Poles, Overcoupling, & Short-Range Universality):** Exact causal complex $S_{00}(\mathcal{E})$ pole fits (`RMS` $= 4.8\times 10^{-4}\text{--}2.0\times 10^{-3}$) show every closed-channel resonance is **deeply overcoupled** ($(\Gamma_{\rm rel}+\Gamma_{\rm SR})/\Gamma_{\rm in} = 18\text{--}184$, with $\Gamma_{\rm in} = 0.06\text{--}3.2\,\mu\mathrm{K}$ vs. $\Gamma_{\rm rel} + \Gamma_{\rm SR} = 13\text{--}100\,\mu\mathrm{K}$), explaining their modest peak amplitudes ($\Delta P_{\rm loss} \approx 4\Gamma_{\rm in}/(\Gamma_{\rm rel}+\Gamma_{\rm SR}) \ll 1$) and universal persistence across all short-range boundary phases $\phi_{\rm SR} \in [0, \pi)$ at $y_{\rm SR}=0$.
4. **Theorem 4 (2D Maxwell–Boltzmann Thermal Averaging & Experimental Verdict):** Individual Feshbach resonances do **not** enhance or appear individually in the measured $T \approx 100\,\mu\mathrm{K}$ intermediate-field loss of `arXiv:2505.09592`. The measured $\sim 40\,\mathrm{V/cm}$ peak ($\sim 6.5\times 10^{-10}\,\mathrm{cm^3/s}$) is quantitatively accounted for by open-channel dipolar relaxation across $M_{\rm tot} = 0, \pm 1, \pm 2$ ($5.00\times 10^{-10}\,\mathrm{cm^3/s}$ at $35\,\mathrm{V/cm}$, $94\text{--}99\%$ thermal survival). Kinetic thermal broadening ($\Delta\mathcal{E}_{\rm th} \approx 18\text{--}27\,\mathrm{V/cm}$, $100\times$ larger than Gaussian ODT trap-depth broadening $\sigma_{\mathcal{E},\rm ODT} = 0.16\,\mathrm{V/cm}$) erases III-B completely and smears IV-A/IV-B into a smooth $\sim 35\,\mathrm{V/cm}$-wide shelf ($1.62\times$ above $160\,\mathrm{V/cm}$) buried within the experimental impurity-background uncertainty ($\delta k_{\rm bg} = \pm 3\times 10^{-11}\,\mathrm{cm^3/s}$). Cooling to $T \lesssim 10\text{--}30\,\mu\mathrm{K}$ resolves IV-A ($2.33\text{--}3.31\times$) and III-B ($+80\%$, $5\times k_{\rm SR}$), while $T \lesssim 3\,\mu\mathrm{K}$ ($\delta\mathcal{E} \lesssim 0.2\,\mathrm{V/cm}$) resolves the IV-A/IV-B hyperfine doublet.

## Files

- `proof.md` — Complete mathematical and physical proof (Theorems 1–4, Tables 1–4, verified citations).
- `caoh_cc_solver.cpp` — Portable C++17 + OpenMP + LAPACK close-coupling scattering engine (Manolopoulos 1986 log-derivative propagator, exact $\mathcal{R}_y$ symmetry, causal channel ablations, and 2D $(E_{\rm coll}, \mathcal{E})$ thermal-grid sweep).
- `caoh_qbound_solver.cpp` — Portable C++17 + OpenMP + LAPACK adiabatic pair-potential diagonalizer and Johnson (1978) multichannel log-derivative $Q$-space bound-state and radial-wavefunction solver.
- `verify_all.py` — End-to-end automated verification script that compiles both C++17 solvers and independently verifies all four theorems.
- `verification_output.txt` — Captured stdout from a complete live execution of `verify_all.py`.
- `log.md` — Research, diagnostic, and verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported directly from the solver session log.
- `SHA256SUMS` — SHA-256 manifest for all repository files in this directory.

## Reproducing the Verification

Requires Python 3.10+ (`numpy`, `scipy`), a C++17 compiler (`g++` or `clang++`) with OpenMP, and LAPACK/BLAS (`-lopenblas` / `-llapack -lblas` / macOS `-framework Accelerate` / SciPy's bundled OpenBLAS, auto-detected by `verify_all.py`).

```bash
shasum -a 256 -c SHA256SUMS
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 python3 -B verify_all.py
```

## License

Text and data are licensed under CC BY 4.0; code (`caoh_cc_solver.cpp`, `caoh_qbound_solver.cpp`, `verify_all.py`) is licensed under Apache-2.0.
