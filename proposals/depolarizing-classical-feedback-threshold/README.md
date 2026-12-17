# Highest Noise Threshold Admitting a Classical-Feedback Advantage on the Qubit Depolarizing Channel

Supporting calibration and verification code for the Physics Commons problem proposal asking for the exact supremum $p_* \in [0, 2/3]$ of depolarizing noise parameters $p$ at which unlimited noiseless classical feedback strictly increases the classical capacity $C_{\leftarrow}(\mathcal{D}_p)$ of the qubit depolarizing channel $\mathcal{D}_p(\rho) = (1-p)\rho + p I_2/2$ above its unassisted capacity $C(\mathcal{D}_p) = 1 - h_2(p/2)$.

## Quick start

```bash
python3 verify.py
```

Running `verify.py` executes four calibration checks in under 1 second:

1. **Choi CPTP and entanglement-breaking boundary ($p = 2/3$):** Verifies CPTP of $\mathcal{D}_p$ and exact partial-transpose eigenvalues $\{(1-p/2)/2^{\times 3}, (3p/2 - 1)/2\}$, confirming entanglement-breaking iff $p \ge 2/3$.
2. **Exact reproduction of published bounds (Wilde `arXiv:2610.04831`, Table 1 & Sec. 7; Ding et al. `arXiv:2010.01058`, Fig. 6):** Independently computes $C(\mathcal{D}_p)$, $C_E(\mathcal{D}_p)$, the symmetry-reduced $\Upsilon$-converse $\Upsilon(\mathcal{D}_p)$, the flagged-extension bound $U_{\mathrm{flag}}(p, 2)$, and the high-precision entanglement-of-formation potential converse $U_F(\mathcal{D}_p)$, matching all 10-digit entries of Table 1 (`p = 0.10, 0.25, 0.40, 0.50`) to `< 1e-9` and confirming $C < U_F < U_{\mathrm{flag}} < \Upsilon < C_E$.
3. **High-precision strictness near $p \to (2/3)^-$ (Wilde Prop. 7.2):** Verifies strictly positive gap $U_F(\mathcal{D}_p) - C(\mathcal{D}_p) > 0$ at $p = 0.55, 0.58, 0.60$ using 60-digit `mpmath` arithmetic with logarithmic resolution near $r = 1$.
4. **Negative controls:** Confirms exact collapse $U_F(\mathcal{D}_p) = C(\mathcal{D}_p)$ for $p \ge 2/3$ and verifies rejection of invalid rate claims exceeding $U_F(\mathcal{D}_p)$ or claiming a strict feedback advantage inside the entanglement-breaking region $p \ge 2/3$.

## Checking a candidate rate

To test whether a proposed feedback-assisted rate `R` (in bits per channel use) at depolarizing noise `p` is consistent with known converses and strictly beats $C(\mathcal{D}_p)$:

```bash
python3 verify.py --check-rate 0.5 0.1888
```

## Primary references

- C. King, *The capacity of the quantum depolarizing channel*, IEEE Trans. Inf. Theory **49**, 221–229 (2003), `arXiv:quant-ph/0204172`.
- D. Ding, S. Khatri, Y. Quek, P. W. Shor, X. Wang, and M. M. Wilde, *Bounding the forward classical capacity of bipartite quantum channels*, IEEE Trans. Inf. Theory **69**, 3034–3061 (2023), `arXiv:2010.01058`.
- M. M. Wilde, *Entanglement-of-formation potentials for feedback-assisted classical communication and randomness distillation*, `arXiv:2610.04831` (October 2026).
- Catalog pointer: QIQCOP Zoo record `op_4971360439c39226`, https://qiqc-op.com/problem/op_4971360439c39226/.

## Files

- `verify.py` — standalone calibration and candidate-rate verification script
- `verification_output.txt` — exact stdout of `python3 verify.py`
- `issue_draft.md` — full Physics Commons problem proposal
- `title.txt` — proposed GitHub issue title
