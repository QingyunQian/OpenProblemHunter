# PC-005387: Nonspherical Perturbative Stability of Area-Constrained Einstein–Maxwell Wormholes

Complete analytical proof and independent symbolic/numerical verification resolving Physics Commons open problem **PC-5387** (`PC-005387`) in asymptotically flat Euclidean Einstein–Maxwell theory in all dimensions $D \ge 4$.

## Main Result

**YES — the scalar harmonic sector ($\ell \ge 1$) contains physical, constraint-preserving negative modes in every dimension $D \ge 4$ on both saddles, while the tensor ($D \ge 5$, $\ell \ge 2$) and vector ($D \ge 4$, $\ell \ge 1$) harmonic sectors are strictly positive definite (no negative modes).**

| Sector on $S^{D-2}$ | Dimensions & $\ell$ | Two-Boundary RN Wormhole | Multi-Boundary Hyperbolic-Core Wormhole |
| :--- | :--- | :--- | :--- |
| Tensor ($\mathbb{T}_{mn}$) | $D \ge 5$, $\ell \ge 2$ | Strictly positive (Theorem 1) | Strictly positive (Theorem 1) |
| Vector ($\mathbb{V}_m$) | $D \ge 4$, $\ell \ge 1$ | Strictly positive (Theorem 2) | Strictly positive in large-charge regime $f_i(R_0) \to 0^+$ (Theorem 2) |
| Scalar ($Y_\ell$) | $D \ge 4$, $\ell \ge 1$ | **Negative modes** for all $D \ge 4$, $\ell \ge 1$, $k \in \mathbb{Z}$ in $\mathbb{Z}_2$-odd channel (Theorem 3) | **Two negative-mode mechanisms** (Theorem 4): (A) junction-localized collar modes for all $D \ge 4$, $\ell \ge 1$; (B) brane-independent pure-core bulk Dirichlet tachyonic modes for all $D \ge 6$, $2 \le \ell \le D - 4$ |

## Contents

- [proof.md](proof.md): Complete, self-contained derivation and proofs of Theorems 1–4.
- [verify_all.py](verify_all.py): Independent SymPy + NumPy/SciPy verification script checking all background jumps, exact harmonic reductions, kinetic-matrix positivity, Kodama–Ishibashi $S$-deformations, closed-form negative modes, 4D $\mathbb{Z}_2$-even DtN positivity, and hyperbolic-core Dirichlet Rayleigh bounds across $D \in \{4, 5, 6, 7, 10, 20\}$.
- [verification_output.txt](verification_output.txt): Exact reproducible stdout of `verify_all.py` (`ALL VERIFICATION CHECKS PASSED`).
- [log.md](log.md): Research and verification summary log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted research and verification trajectory.
- [SHA256SUMS](SHA256SUMS): SHA-256 integrity checksums for all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
```

Verify checksums:

```bash
shasum -a 256 -c SHA256SUMS
```
