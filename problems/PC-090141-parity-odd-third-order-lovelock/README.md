# PC-90141: Complete Classification of Parity-Odd Third-Order Metric Field Equations in All Dimensions $n \ge 3$ and All Signatures $`(r, s)`$

Complete **`full solution`** to OpenRSI Physics Commons **PC-90141** ([Issue #1773](https://github.com/OpenRSI-Foundation/physics-commons/issues/1773)), extending Navarro & Navarro (`arXiv:2612.24992v1`, 15 Dec 2026) and Anderson & Pohjanpelto (`arXiv:1202.5811v1`) to every dimension $n \ge 3$ and every pseudo-Riemannian signature $`(r, s)`$ with $r + s = n$, with zero a priori assumptions of polynomiality, scaling homogeneity, or variationality.

## Main Result

The real vector space $`\mathcal{V}_{n, (r, s)}^{\mathrm{odd}}`$ of all smooth natural divergence-free parity-odd symmetric covariant $`2`$-tensors on the full $`3`$-jet bundle $`J^3\operatorname{Met}_{(r, s)}`$ is finite-dimensional with signature-independent dimension:

$$
\dim_{\mathbb{R}} \mathcal{V}_{n, (r, s)}^{\mathrm{odd}} \;=\; \begin{cases}
0 & \text{if } n \equiv 1 \pmod 4 \quad (n = 5, 9, 13, \dots), \\
0 & \text{if } n \equiv 2 \pmod 4 \quad (n = 6, 10, 14, \dots), \\
p(k) & \text{if } n = 4k - 1 \quad (n = 3, 7, 11, \dots), \\
k & \text{if } n = 4k \quad (n = 4, 8, 12, \dots),
\end{cases}
$$

with explicit bases valid in every signature $`(r, s)`$:
- **$`n = 4k - 1`$ ($`k \ge 1`$)**: The $`p(k)`$ generalized Cotton tensors $`\{C_{P_\lambda} : \lambda \vdash k\}`$ (Euler–Lagrange tensors of gravitational Chern–Simons $`(4k-1)`$-forms $`\operatorname{CS}_{P_\lambda}(\Gamma)`$, weight $w = 4k-1$, $`g_3`$-degree $`m = 1`$).
- **$`n = 4k`$ ($`k \ge 1`$)**: A new explicit family of $k$ third-order Euler–Lagrange tensors $`H_{4k, K} := \mathrm{E}(\mathcal{C}_{4k, K})`$ ($`K = 2k+1, \dots, 3k`$) from the curvature scalar Lagrangians $`\mathcal{C}_{4k, 2k+j} := \operatorname{tr}_{\Lambda^{2k}}((\star \widehat{T}^{(j)})(\star \widehat{T}^{(k)})^2)`$ with $`T^{(p)} := R^{\wedge p} \wedge g^{\wedge(2k-2p)}`$ (exact fourth-order cancellation in every signature by 3-set pigeonhole; weight $w = 2K$, $`g_3`$-degree $m = 2$; recovering Navarro–Navarro Theorem B at $`k = 1, n = 4`$).

## Session evidence for review

[Read the event guide](trace/README.md) · [177 timestamped tool events](trace/session_trajectory_redacted.jsonl) · [Check the export against the released files](trace/check_export.py)

## Contents

- `proof.md` — Complete, self-contained publication-grade proof covering all $n \ge 3$ and all signatures $`(r, s)`$.
- `verify_all.py` — Standalone verification script (4 comprehensive exact-integer, mod-$`p`$, representation-theoretic, polarization, product-manifold, and curved metric-level PDE test suites; ~30s wall-clock, exit code 0).
- `verification_output.txt` — Clean stdout from `python3 verify_all.py`.
- `log.md` — Research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI solver trajectory.
- `SHA256SUMS` — SHA-256 checksums of all package files.

## Quick Verification

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
