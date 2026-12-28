# PC-90993 · Global stripe optimality at the transverse threshold with a weighted endpoint argument


Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The linked file is a retrospective summary. No fuller publishable export of the discovery session is present in the materials available for this revision. The verification output records a reproducibility check only.

The proposed equality $c_{\rm g}(m)=c_*(m)$ for all $0<m<1$ is retained. The revised proof allows unrelated one-sided angular traces at radial zeros. A domain variation gives a common Hamiltonian. Weighted flux and convexity force positive inward slopes at any zero, implying $H>0$ and hence $A>0$. The Wronskian identity on a single positive component then excludes zeros without any interpolation across the corner.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9868#issuecomment-8114310429) · [Revised proof](proof.md)

## Contents

- `proof.md` — Revised proof covering the exact 2D-to-1D $y$-RMS reduction, Theorem 1 (1D Circle Lemma at $\gamma = 53/20$), Theorem 2 (100% pure-analytic Exact Bogomolny Stripe Inequality closing all $k \ge 2$ modes and 1D optimality), and Theorem 3 (1D Master Inequality $k = 1$ via Exact Hamiltonian Wronskian Rigidity for all $m \in (0, 1)$ and arbitrary bump counts).
- `verify_all.py` — Deterministic, self-contained verification script (~10 s single-threaded runtime) certifying all SymPy exact identities, exact rational AM-GM bounds, rigorous `mpmath.iv` interval-arithmetic branch-and-bound enclosures, pure-analytic elliptic identities, and independent randomized numerical stress tests.
- `verification_output.txt` — Captured complete stdout of `verify_all.py`.
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Original retrospective summary.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## Reproducing the Verification

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `mpmath`.
