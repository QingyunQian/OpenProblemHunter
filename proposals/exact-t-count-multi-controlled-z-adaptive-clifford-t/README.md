# Exact Minimum $T$-Count of the $N$-Qubit Multi-Controlled-$Z$ Gate under Adaptive Clifford+$T$ Synthesis

This directory contains the Physics Commons `[New problem]` proposal and independent calibration suite for determining the exact minimum worst-case $T$-count $T^*(N)$ (and ancilla-constrained minimum $T^*(N, a)$) of implementing the $N$-qubit multi-controlled-$Z$ gate $C^{N-1}Z$ via exact adaptive Clifford+$T$ circuits with clean ancillas, mid-circuit Pauli measurements, and classical feedforward.

## Contents

- `title.txt` — Issue title for `OpenRSI-Foundation/physics-commons`.
- `issue.md` — Full 12-heading proposal matching `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library calibration and exact circuit/monotone verification script (`< 0.05s`).
- `verification_output.txt` — Captured deterministic output of `verify.py`.

## Running Verification

```bash
python3 -W error -B verify.py
```

The script verifies:
1. Exact statevector correctness (on all computational basis states and both measurement outcomes) of the 4-$T$ adaptive $\mathrm{CCZ}$ (`N=3, a=1`) and Gidney–Jones 6-$T$ adaptive $\mathrm{CCCZ}$ (`N=4, a=1`).
2. Exact Pauli spectra, stabilizer nullities $\nu(|C^{N-1}Z\rangle) = N$, and dyadic monotones $\mu_2(|C^{N-1}Z\rangle) = N - 2$ (Beverland et al. 2020, Prop. 4.1–4.2 and Lemma 6.6) for $N = 3, 4, 5, 6$.
3. Quantitative calibration across Jones/Gidney ($4N-8$), Gidney–Jones/Nakanishi–Todo ($4N-10$ for $a = N-3$), Khattar–Gidney ($2N-5$ Toffolis for $a = 1$), and live QArena `mcz` records.
