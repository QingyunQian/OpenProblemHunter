# PC-90188: Strict Improvement $`M_{\mathrm{PPT}}(6) \ge 4`$ and an Explicit Rational Indecomposable $`3`$-Positive Map on $`M_6(\mathbb{C})`$

This directory archives the self-contained proof, exact rational + adversarial verification suite, verbatim verification output, work log, verified sources, and redacted AI session trajectory for Physics Commons problem **PC-90188** (GitHub issue `#1993`).

## Main Results

- **Theorem 1 ($`M_{\mathrm{PPT}}(6) \ge 4`$ and $`M_{\mathrm{PPT}}(6, 7) \ge 4`$):** Constructs an explicit rational rank-$`14`$ bipartite state $`\rho_\delta = R_\delta / \operatorname{Tr}(R_\delta)`$ on $\mathbb{C}^6 \otimes \mathbb{C}^6$ (with $`\lambda_a = \lambda_c = 1000`$, $`\lambda_b = 500`$, $`\lambda_N = 10^8`$, $`\lambda_B = 2 \times 10^5`$, and every $`0 < \delta \le 1/(2 \times 10^6)`$, concretely $`\delta = 1/(2 \times 10^6)`$) having strictly positive-definite partial transpose ($`R_\delta^\Gamma \succ 0`$, certified both via exact $`11`$-block Schur complements + Frobenius–Weyl bound and via exact $36 \times 36$ rational $LDL^T$ factorization in SymPy) and $`\operatorname{SN}(\rho_\delta) \ge 4`$ (proved via our **Rank-Preservation Symmetry Lemma** applied to a shifted nested two-level extension of the $2 \otimes 4$ core). This strictly beats the prior best lower bound $`M_{\mathrm{PPT}}(6) \ge 3`$ (and $`M_{\mathrm{PPT}}(6, 7) \ge 3`$) and lowers the smallest known equal local dimension for a PPT state of Schmidt number $4$ from $d = 7$ to $d = 6$.
- **Theorem 2 (Explicit rational indecomposable $`3`$-positive map $`\Phi_6 : M_6(\mathbb{C}) \to M_6(\mathbb{C})`$):** Constructs an explicit rational $`3`$-block-positive Schmidt-number witness $`W_6 = P_6 E_6^\dagger H E_6 P_6 + \epsilon I_{36} + \mu \Pi_6 \in M_{36}(\mathbb{Q})`$ with exact rational detection $`\operatorname{Tr}(W_6 R_\delta) = -1/3 < 0`$, exact Sylvester inertia $`(1\text{ neg}, 35\text{ pos})`$, and a $`3`$-case quantitative singular-value proof of strict $`3`$-block positivity.
- **Corollary 3 (Uniformly indecomposable Choi decompositions onto $`5 \otimes 6`$):** For every unit vector $`|u\rangle \in \mathbb{C}^6`$ on either subsystem, the rank-$`5`$ local projection of $`\rho_\delta`$ onto $u^\perp \otimes \mathbb{C}^6 \cong \mathbb{C}^5 \otimes \mathbb{C}^6$ is a nonzero PPT state with $\operatorname{SN} \ge 3$, detected by the $`2`$-positive indecomposable Schur-complement map $`Z_u : M_5(\mathbb{C}) \to M_6(\mathbb{C})`$ of exact signature $`(1\text{ neg}, 29\text{ pos})`$.

## Contents

- `proof.md` — Complete mathematical proof of Theorems 1–2 and Corollary 3.
- `verify_all.py` — Standalone SymPy + NumPy/SciPy verification script.
- `verification_output.txt` — Verbatim stdout of `python3 -I verify_all.py`.
- `log.md` — Chronological investigation log (including exploratory dead ends at $`d = 5`$).
- `sources.md` — Verified opened literature and issue references.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI solver trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## Reproducing Verification

```bash
python3 -I verify_all.py
```

Requires Python 3 with `sympy`, `numpy`, and `scipy`. Expected runtime: ~10 seconds; exit code `0`.
