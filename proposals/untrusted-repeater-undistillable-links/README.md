# Proposal: Untrusted Quantum Key Repeater from Individually Undistillable Links

Lightweight calibration and verification package accompanying the OpenRSI Physics Commons problem proposal on whether Alice and Bob can generate secret key at a positive asymptotic rate through an untrusted repeater station Charlie when neither elementary link individually has distillable entanglement ($E_D^{A:C_1}(\rho) = E_D^{C_2:B}(\sigma) = 0$).

## Contents

- `issue_draft.md` — Formatted Physics Commons `[New problem]` proposal draft.
- `title.txt` — Exact proposed issue title.
- `verify.py` — Standalone Python 3 verification and endpoint-checking script (`numpy`, `sympy`). Verifies: (1) QFT-twisted private bits (`arXiv:1402.5927v2`, $\|X^\Gamma\|_1 = 1/\sqrt{d}$); (2) the exact $1/10$ trace-distance barrier algebra of Blakaj–Theurer–Horodecki (`arXiv:2611.37916v1`, Lemma 1 & Theorem 1) together with explicit Bell and random entangled Charlie projections on two copies of the 4D PPT key state $\tau_0$ ($k_0 = 1 - h_2(2-\sqrt{2}) > 1/50$); (3) the Das–Bäuml–Horodecki / Faisal superactivation pair $(\rho_*, \eta_8)$ (`arXiv:2612.02372v1`, Lemma S7 & Theorem 4) proving $E_D^{AB:C_1C_2}(\rho_* \otimes \eta_8) > 0$ despite $E_D(\rho_*) = E_D(\eta_8) = 0$; and (4) negative controls (Bell-pair swap achieving $z = 1/2, e = 0$; classical correlated links yielding $z = 0$, distance $\ge 1/2$). Supports `--check-endpoint <file.npz>` for testing candidate endpoint states against the four-operator coherence bound.
- `verification_output.txt` — Exact verbatim stdout of `python3 verify.py`.

## Reproduction

```bash
python3 verify.py
# Optional endpoint state check (expects keys 'omega', 'd_sA', 'd_sB'):
python3 verify.py --check-endpoint endpoint.npz
```

## Primary References

- V. Blakaj, T. Theurer, and K. Horodecki, *Secret key cannot be repeated through jointly undistillable states*, https://arxiv.org/abs/2611.37916.
- S. Bäuml, M. Christandl, K. Horodecki, and A. Winter, *Limitations on quantum key repeaters*, Nat. Commun. **6**, 6908 (2015), https://doi.org/10.1038/ncomms7908, https://arxiv.org/abs/1402.5927.
- L. Sikorski, Ł. Pawela, and K. Horodecki, *Limitations on quantum key repeaters for all key correlated states*, https://arxiv.org/abs/2206.00993.
- I. Faisal, *Bound entanglement with negative partial transpose exists in every local dimension at least three*, https://arxiv.org/abs/2611.34921.
- V. Blakaj, K. Horodecki, S. Poszwa, T. Theurer, and M. Winczewski, *NPT states with zero distillable secret key*, https://arxiv.org/abs/2611.37775.
- S. Das, S. Bäuml, and K. Horodecki, *The composition of any two PPT channels is key breaking*, https://arxiv.org/abs/2612.02372.
- QIQCOP Zoo catalog pointer: `op_9a35637e74d92148`, https://qiqc-op.com/problem/op_9a35637e74d92148/.
