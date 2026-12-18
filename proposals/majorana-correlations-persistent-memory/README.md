# Proposal: Quadratic Copy Lower Bound for Majorana Cross-Correlations with Persistent Quantum Memory

Calibration and verification suite accompanying the Physics Commons `[New problem]` proposal on whether estimating all bipartite quadratic Majorana cross-correlations $(i a_j a_k) \otimes (i b_\ell b_m)$ to additive error $1/8$ with an $n^3$-dimensional persistent quantum memory register requires $\Omega(n^2)$ copies.

## Contents

- `verify.py` — Standalone Python 3 (`numpy`) calibration and witness checker. Verifies:
  1. Exact Jordan–Wigner Majorana anticommutation $\{c_j, c_k\} = 2\delta_{jk} I$ and Hermiticity on $n = 2, 3$ qubits, round-robin 1-factorization into $q^2 = (2n-1)^2$ commuting product matchings covering all $M = [n(2n-1)]^2$ cross observables (plus the $2n$-matching partition of the $(2n)^2$ cross-mode pairs), and the exact adjacent-swap Clifford compiler (`arXiv:2611.05792v1`, Prop. 9.3).
  2. Global parity-twisted Clifford embedding on $L = 4n = 8$ modes ($n = 2$ per subsystem), tracial orthonormality of all $36$ cross observables, and the fourth-moment conjugation identity $\mathcal{A}^4 = (3L^2 - 2L)\mathrm{id} + (12L - 16)\mathcal{P}_2 + 24\mathcal{P}_4$ (`arXiv:2611.05792v1`, Eq. (109)).
  3. Two-copy Bell-basis simultaneous diagonalization of $P \otimes P$ across all $4^4 = 256$ four-qubit Paulis, exact expectation extraction $|\operatorname{Tr}(\rho C)|^2$ and $\operatorname{Tr}(\rho C)\operatorname{Tr}(\sigma C)$ on an entangled non-Gaussian mixed state, and two-copy Bell sign-blindness on $\rho \otimes \rho$.
  4. Negative controls (overlapping-index non-commutation $[i a_1 a_2, i a_2 a_3] \neq 0$, sign-flipped $\rho \otimes \rho$ indistinguishability) and exact numerical comparison of the `arXiv:2611.05792v1` finite lower bound (Eq. (118)) at $K = \lfloor \sqrt{n} \rfloor$ vs. $K = n^3$ against the commuting-matching upper bound (Prop. 9.3, Eq. (124)) at $\epsilon = 1/8$.
  5. CLI modes `--check-json <file>` and `--check-npz <file>` for validating explicit bipartite fermionic state families or sequential adaptive protocol transcripts with $K \le n^3$ retained quantum dimension.
- `verification_output.txt` — Verbatim output of `python3 verify.py`.
- `trace/session_trajectory_redacted.jsonl` — Redacted research and verification trajectory.
- `SHA256SUMS` — SHA-256 digests of `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` — Proposed Physics Commons issue title.
- `issue.md` — Full Physics Commons `[New problem]` issue text matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Reproduction

```bash
python3 verify.py
```

To verify an explicit bipartite state family or sequential adaptive protocol transcript stored in JSON or NPZ:

```bash
python3 verify.py --check-json candidate.json
python3 verify.py --check-npz candidate_states.npz
```

## Primary References

- Y. Tao and H. Shen, *Structural Lower Bounds for Quantum Property Estimation with Persistent Memory*, preprint (November 4, 2026), [arXiv:2611.05792v1](https://arxiv.org/abs/2611.05792v1) (Sec. 5.3, Thm. 2.7, Sec. 9.3, Prop. 9.3, Eq. (109), Eq. (118), Eq. (124)).
- Y. Tao and H. Shen, *Quantum Memory Fano: Many-Observable Lower Bounds for Quantum Property Estimation with Persistent Memory*, preprint (December 14, 2026), [arXiv:2612.21355v1](https://arxiv.org/abs/2612.21355v1) (Thms. 2.7–2.8, Sec. 2.5, Sec. 8).
- R. King, D. Gosset, R. Kothari, and R. Babbush, *Triply Efficient Shadow Tomography*, PRX Quantum **6**, 010336 (2025), [arXiv:2404.19211v1](https://arxiv.org/abs/2404.19211v1) (Thm. 6, Thm. 10).
- Catalog pointer: QIQCOP Zoo record `op_dc24864a357ab2ed` (https://qiqc-op.com/problem/op_dc24864a357ab2ed/).
