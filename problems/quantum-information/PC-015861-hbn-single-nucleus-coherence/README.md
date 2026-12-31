# PC-015861 — Single-Nucleus Coherence in hBN Beyond the Electron Relaxation Limit

**Physics Commons ID:** `PC-015861` (`quantum_information | numerical_bound`)  
**Question:** Once electron spin population relaxation ($T_{1,e}$) makes a negligible contribution during storage, what nuclear Hahn-echo phase-coherence time $T_{2,n}$ can the $^{13}\text{C}$–carbon-defect register in hexagonal boron nitride (hBN) sustain, and which remaining interaction governs the decay of the nuclear phase?

## Executive Summary

Using an exact microscopic spin Hamiltonian calibrated directly against the primary experimental defect parameters and HSE06 hyperfine tensors of Gao et al. (*Nature* **643**, 943 (2025), `arXiv:2409.01601`; `arXiv:2509.23170`), bulk hBN electric-field-gradient (EFG) parameters (Lee, Park, & Seo, *npj 2D Mater. Appl.* **6**, 60 (2022); Ye, Seo, & Galli, *npj Comput. Mater.* **5**, 44 (2019); Tárkányi & Ivády, `arXiv:2505.03292`), and four cross-validated many-body quantum spin-bath methods (**`CCE-2/3`**, pure-bath-state **`MC-CCE-2`**, full 4-level electron–nucleus **`gCCE-2`/`MC-gCCE-2`**, and 7-spin Chebyshev exact-diagonalization-calibrated **3D conserved-magnetization lattice spin diffusion**), we establish a complete three-regime quantitative phase diagram for $T_{2,n}$ once $T_{1,e} \to \infty$:

| Storage / Field Regime | Natural Bulk hBN $T_{2,n}$ (Hahn Echo) | Primary Governing Decoherence Interaction | Key Control / Enhancement |
| :--- | :---: | :--- | :--- |
| **Regime A1:** Paramagnetic $S=1/2$, aligned ($\theta_B = 0^\circ$), high field ($B_0 \ge 0.5\text{--}3\,\text{T}$) | **$7.3\,\text{ms}$** (calibration bracket **$5.9\text{--}9.0\,\text{ms}$**, $n \approx 2.90$; universal to $0.4\%$ across $\text{C}_B\text{O}_N^+$ and $\text{C}_B^+\text{C}_N^0$) | **Quadrupole-restricted $^{11}\text{B}$–$^{11}\text{B}$ flip-flop spin diffusion outside the $R_{\rm fc} \approx 16\text{--}20\,\text{\AA}$ electronic frozen core** ($99.8\%$ $^{11}\text{B}$, $0.2\%$ $^{10}\text{B}$, $0.1\%$ $^{14}\text{N}$; quadrupole suppression boosts $T_{2,n}$ by $1.40\times$ from $5.21\,\text{ms}$) | $\text{h}^{10}\text{B}^{14}\text{N}$ bulk: **$21.9\,\text{ms}$** ($3.01\times$); natural monolayer: **$15.3\,\text{ms}$**; $\text{h}^{10}\text{B}^{14}\text{N}$ monolayer: **$46.8\,\text{ms}$**; $S=1$ ($|m_S|=1$) bulk: **$9.5\,\text{ms}$** |
| **Regime A2:** Paramagnetic $S=1/2$, strictly aligned ($\theta_B = 0^\circ$), experimental field $B_0 = 71.8\,\text{mT}$ | **$8.8\text{--}11.2\,\text{ms}$** ($11.15\,\text{ms}$ at HSE $A_\perp = 53.2\,\text{MHz}$; $8.81\,\text{ms}$ at $A_\perp = 102\,\text{MHz}$) | **Same frozen-core $^{11}\text{B}$–$^{11}\text{B}$ dipolar diffusion**, further suppressed by destructive Zeeman–hyperfine interference near the exact **nuclear clock transition** $B_{\rm clock} = \frac{|A_\perp|}{2\sqrt{\gamma_e\gamma_{^{13}\text{C}}}} = 48.6\,\text{mT}$ ($\gamma_{n,\parallel}^{\rm eff} = 0.543\,\gamma_{^{13}\text{C}}$ at $71.8\,\text{mT}$) | Tuning to $B_0 \approx B_{\rm clock} = 48.6\,\text{mT}$ suppresses linear $\partial f/\partial B_z$ to $< 0.2\%$ of $\gamma_{^{13}\text{C}}$ |
| **Regime B:** Paramagnetic $S=1/2$, low field ($B_0 = 71.8\,\text{mT}$) with small field tilt ($\theta_B \approx 2^\circ\text{--}5^\circ$) | **$0.46\text{--}3.0\,\text{ms}$** (`gCCE-2`: $2.99\,\text{ms}$ at $2^\circ$, $1.08\,\text{ms}$ at $3^\circ$, $0.456\,\text{ms}$ at $5^\circ$; `MC-gCCE-2`: $0.597\,\text{ms}$ at $5^\circ$; minimum $0.124\,\text{ms}$ at $45^\circ$) | **First-order anisotropic-hyperfine electron-tilt bath amplification**: nuclear-state-dependent electron canting $\Delta\langle S_{x'}\rangle = \frac{(A_{zz}^2-A_\perp^2)\sin\theta_B\cos\theta_B}{2\omega_e[1-(A_{\rm eff}/2\omega_e)^2]A_{\rm eff}}$ amplifies central coupling to inner-shell bath spins by $17.3\times$ at $5^\circ$ ($2\times 2$ ablation: isotropic $A_0$ restores $T_{2,n} = 14.9\,\text{ms}$, $33\times$ longer) | Aligning $\mathbf{B}_0 \parallel c$ ($\theta_B \to 0^\circ$) or raising $B_0 \ge 0.5\text{--}1\,\text{T}$ ($1/B_0$ scaling) completely quenches this channel ($L(15\,\text{ms}) = 0.993$ at $3\,\text{T}$) |
| **Regime C:** Electron-shelved / ionized diamagnetic state ($S=0$, no frozen core) | **$0.37\text{--}0.64\,\text{ms}$** for $^{13}\text{C}_B$ (`CBON0`: `CCE-2` $0.375\,\text{ms}$, inner `CCE-3` $0.456\,\text{ms}$, `MC-CCE-2` $0.623\,\text{ms}$, 3D diffusion $0.64\,\text{ms}$); **$0.20\text{--}0.27\,\text{ms}$** for $^{13}\text{C}_N$ (`CBCN0`: `CCE-2` $0.201\,\text{ms}$, `MC-CCE-2` $0.239\,\text{ms}$, 3D diffusion $0.27\,\text{ms}$) | **Direct un-frozen inner-shell $^{11}\text{B}$–$^{11}\text{B}$ magnetic dipole-dipole flip-flops** ($>99\%$ of decay rate; $^{10}\text{B}$-only and $^{14}\text{N}$-only each yield $\approx 3.8\,\text{ms}$); strongly site-dependent because $^{13}\text{C}_N$ has 3 nearest-neighbor B atoms at $1.446\,\text{\AA}$ vs 2nd-shell B at $2.504\,\text{\AA}$ for $^{13}\text{C}_B$ | Local defect EFG disorder ($\delta C_Q = 0.5\text{--}2.0\,\text{MHz}$) extends `CBON0` to $1.7\text{--}2.0\,\text{ms}$ (`MC-CCE-2`); $\text{h}^{10}\text{B}^{14}\text{N}$ reaches $1.62\text{--}1.67\,\text{ms}$ (`CBON0`) / $0.68\text{--}0.72\,\text{ms}$ (`CBCN0`) |

Adding the room-temperature electron relaxation rate $1/T_{1,e}$ ($T_{1,e} = 144\,\mu\text{s}$ in Gao et al. 2025) immediately reconciles the observed room-temperature nuclear Hahn-echo time $T_{2,n}^{\rm RT} = 162\,\mu\text{s}$ (with $1/(2T_{1,e}) \approx (288\,\mu\text{s})^{-1}$ in the single-flip limit or $\approx (144\text{--}210\,\mu\text{s})^{-1}$ including cross-relaxation / tilted bath dephasing).

## Repository Contents

- `proof.md` — Complete mathematical derivations, microscopic Hamiltonian specification, primary experimental parameter extraction, multi-method numerical benchmarks, ablation tables, and epistemic error bounds.
- `src/hbn_nuclear_cce.cpp` — Self-contained C++17/OpenMP spin-bath engine implementing complex Hermitian eigensolvers, exact $M$-block `CCE-2` / pure-state `MC-CCE-2`, full 4-level electron–nucleus `gCCE-2`, and 3D lattice conserved-magnetization spin diffusion.
- `verify_all.py` — End-to-end automated verification script checking all exact analytical identities, $4\times 4$ dressed derivatives, compilation and execution of `src/hbn_nuclear_cce.cpp`, independent `scipy.linalg.expm` $64\times 64$ propagator cross-checks (agreement to $1.3\times 10^{-9}$, matching double-precision $\epsilon_{\rm mach}\omega_e T$ accuracy), literature $V_B^-$ benchmarks, cross-method agreement, $2\times 2$ tilt ablation, and room-temperature reconciliation.
- `verification_output.txt` — Saved verbatim output of `verify_all.py`.
- `log.md` — Chronological research, modeling, debugging, and verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS` — Cryptographic integrity manifest for all files in this directory.

## Quick Reproduction

Requires `g++` (C++17 + OpenMP) and Python 3 with `numpy` and `scipy`:

```bash
python3 verify_all.py
```

Set `PC015861_THREADS=<N>` (default `8`) to control OpenMP thread count.
