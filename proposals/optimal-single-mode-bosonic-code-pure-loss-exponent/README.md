# Optimal Single-Mode Bosonic Qubit Entanglement Fidelity Under Pure Photon Loss

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for the fundamental one-shot optimality question of single-mode bosonic quantum error correction (`Albert et al. 2018`; `Zheng et al. 2024`): determining the optimal single-mode qubit entanglement fidelity $F_e^\star(\gamma, \bar{n})$ under the pure-loss channel $\mathcal{E}_\gamma$ and settling whether the hexagonal Gottesman–Kitaev–Preskill (GKP) code achieves the sharp optimal small-loss infidelity exponent $c^\star = \frac{\pi}{\sqrt{3}}$.

## Problem Summary

For a single bosonic mode undergoing pure photon loss $\mathcal{E}_\gamma$ ($\gamma \in (0, 1/2)$), the infinite-energy hexagonal GKP code achieves optimal-recovery infidelity $1 - F_e^{\mathrm{opt}}(\gamma) = \Theta\!\left(\exp\!\left(-\frac{\pi}{\sqrt{3}}\frac{1-\gamma}{\gamma}\right)\right)$ (`Zheng–He–Lee–Noh–Jiang 2024`, Eq. (22) & Lemma 15; `Zheng–He–Lee–Jiang PRL 2024`), which is uniquely optimal among all single-mode GKP lattices by Thue's 2D lattice packing theorem and beats all known cat, binomial, and numerically optimized single-mode codes at moderate-to-high energy (`Albert et al. 2018`; `Wang–Udupa–Hillmann–Chabaud–Ferraro–Ferrini 2026`). However, existing one-shot channel converses are trivial for $\gamma < 1/2$, leaving open both a nontrivial single-mode converse proving $F_e^\star(\gamma) < 1$ with finite small-loss exponent $c^\star < \infty$ and whether $c^\star = \frac{\pi}{\sqrt{3}}$ over all (including non-GKP) single-mode encodings.

## Files

- `verify.py`: Independent Python 3 + NumPy verification suite (`~0.03 s` runtime) verifying pure-loss Kraus completeness, Fock-01 break-even fidelity, Fock-space QEC-matrix Petz fidelities across binomial, cat, square GKP, and hexagonal GKP codes at $\gamma = 0.10$, infinite-energy dual-lattice theta series (`pi/2` vs `pi/sqrt(3)`), and Thue's 2D symplectic packing maximum (`2/sqrt(3)`).
- `verification_output.txt`: Verbatim stdout from running `verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -B verify.py
```
