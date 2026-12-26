# PC-90993: Global Optimality of the 1D Stripe at the Transverse Instability Threshold

**Result:** **YES** — For every elliptic parameter $m \in (0, 1)$, the 1D stripe $U_*(x) = (\operatorname{dn}^2(x \mid m) - R(m))/\sqrt{S(m)}$ is a global maximizer of the exponential-moment dispersion functional at the exact transverse instability threshold $c = c_*(m) = 2 - m + 2\sqrt{1 - m + m^2}$.

## Contents

- `proof.md` — Complete, self-contained proof covering the exact 2D-to-1D $y$-RMS reduction, Theorem 1 (1D Circle Lemma at $\gamma = 53/20$), Theorem 2 (100% pure-analytic Exact Bogomolny Stripe Inequality closing all $k \ge 2$ modes and 1D optimality), and Theorem 3 (1D Master Inequality $k = 1$ via Exact Hamiltonian Wronskian Rigidity for all $m \in (0, 1)$ and arbitrary bump counts).
- `verify_all.py` — Deterministic, self-contained verification script (~10 s single-threaded runtime) certifying all SymPy exact identities, exact rational AM-GM bounds, rigorous `mpmath.iv` interval-arithmetic branch-and-bound enclosures, pure-analytic elliptic identities, and independent randomized numerical stress tests.
- `verification_output.txt` — Captured complete stdout of `verify_all.py`.
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI reasoning and verification trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## Reproducing the Verification

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `mpmath`.
