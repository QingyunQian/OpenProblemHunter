# Proposal: All-Powers Local Entanglement Annihilation vs. Entanglement Breaking

Lightweight calibration and candidate-screening package accompanying the OpenRSI Physics Commons `[New problem]` proposal asking whether a finite-dimensional quantum channel $\mathcal{N} : M_{d_A}(\mathbb{C}) \to M_{d_B}(\mathbb{C})$ that destroys multipartite entanglement across all $n$ output subsystems for every tensor power $n \ge 2$ ($\infty$-locally entanglement annihilating, $\infty$-LEA) must necessarily be entanglement breaking (EB).

## Contents

- `issue.md` — Formatted Physics Commons `[New problem]` proposal draft (12-heading schema).
- `title.txt` — Exact proposed GitHub issue title.
- `verify.py` — Standalone Python 3 verification and candidate-checking script (`numpy`, `scipy`). Verifies:
  1. Sufficiency of the Holevo measure-prepare form: explicit random $3 \to 3$ and $3 \to 4$ EB channels yield exact nonnegative convex product decompositions on entangled $2$- and $3$-partite states.
  2. The qubit depolarizing family $\mathcal{D}_p(X) = (1-p)X + p\operatorname{Tr}(X)I_2/2$ ($\lambda = 1-p$): exact EB threshold $p_{\mathrm{EB}} = 2/3$ ($\lambda = 1/3$), exact $2$-LEA threshold $p_{2\text{-LEA}} = 1 - 1/\sqrt{3}$ ($\lambda = 1/\sqrt{3}$, Moravčíková & Ziman 2010), strict separation of $3$-LEA via the GHZ $1|23$ partial-transpose threshold $\lambda_3^* \approx 0.556693$, and the Christandl–Müller-Hermes–Wolf (`arXiv:1807.01266v2`, Lemma 3.2 / Lemma III.2) qubit no-go construction.
  3. Non-EB negative controls and $d = 3$ benchmarks: extremal qutrit Werner–Holevo channel $\mathcal{W}_3$ (CPTP, NPT witness $W = F_3$, passing $|\Phi_3\rangle^{\otimes 2}$ at the separability boundary yet failing $2$-LEA on embedded $|\Phi_2\rangle$ with partial-transpose eigenvalue $-1/8$), transpose map $\vartheta_3$ (rejected as non-CP), qutrit depolarizing benchmarks, and the explicit CMW19 rank-$3$ $2$-EB non-EB qutrit map.
  4. `--check-npz <file.npz>` screening mode (with positive roundtrip and negative-control self-tests) verifying CPTP, non-EB witnesses (including decomposable/PPT certificates $W J(\mathcal{N}) < 0$), $2$-LEA obstructions, and optional $n$-copy separable decompositions.
- `verification_output.txt` — Verbatim stdout of `python3 verify.py`.
- `trace/session_trajectory_redacted.jsonl` — Redacted research and verification trajectory.
- `SHA256SUMS` — SHA-256 digests of `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.

## Reproduction

```bash
python3 verify.py
# Optional candidate screening (expects 'choi' or 'kraus', optional 'witness'/'witness_P'/'witness_Q', optional 'sep_*'):
python3 verify.py --check-npz candidate.npz
```

## Primary References

- L. Moravčíková and M. Ziman, *Entanglement-annihilating and entanglement-breaking channels*, J. Phys. A: Math. Theor. **43**, 275306 (2010), https://arxiv.org/abs/1006.2502.
- S. N. Filippov, T. Rybár, and M. Ziman, *Local two-qubit entanglement-annihilating channels*, Phys. Rev. A **85**, 012303 (2012), https://arxiv.org/abs/1110.3757.
- A. Müller-Hermes, D. Reeb, and M. M. Wolf, *Positivity of linear maps under tensor powers*, J. Math. Phys. **57**, 015202 (2016), https://arxiv.org/abs/1502.05630.
- M. Christandl, A. Müller-Hermes, and M. M. Wolf, *When do composed maps become entanglement breaking?*, Ann. Henri Poincaré **20**, 2295–2322 (2019), https://arxiv.org/abs/1807.01266.
- G. Aubrun, A. Müller-Hermes, and M. Plávala, *Annihilating entanglement between cones*, https://arxiv.org/abs/2110.11825.
- B. Mallick, N. Ganguly, and A. S. Majumdar, *On the characterization of partially entanglement breaking and annihilating channels*, https://arxiv.org/abs/2411.19315.
- F. La Piana and A. Müller-Hermes, *Annihilating and breaking Lorentz cone entanglement*, https://arxiv.org/abs/2506.14480.
- S. Das, S. Bäuml, and K. Horodecki, *The composition of any two PPT channels is key breaking*, https://arxiv.org/abs/2612.02372.
- QIQCOP Zoo catalog pointer: `op_86703e8398efb2c5`, https://qiqc-op.com/problem/op_86703e8398efb2c5/.
