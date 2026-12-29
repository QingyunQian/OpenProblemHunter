# PC-5103 · Discretization errors for a manufactured ten-component Kerr mode on 24 layouts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5103) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12264#issuecomment-8178082805) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/52b79b45062c4e7276b1fdfad358f8ae098c5248/problems/PC-005103-kerr-lorenz-mmode-preconditioning)

**Partial result.** With an analytic source constructed for the coupled ten-component DG operator, eight radial and eight angular nodes per element yield maximum relative nodal errors $1.09\times10^{-3}$ globally and $8.92\times10^{-4}$ in the outgoing elements across 24 cases. GMRES takes 9–22 steps to relative residual below $10^{-10}$. The proof gives the full per-case table, separates radial and angular refinement for five configurations and derives the sign criterion motivating the layout. The wide-domain shift recommendation and the earlier physical-source order rule are withdrawn.

A controlled test of the proposed light-surface layout and the discretization of the coupled Kerr mode equations. The source is manufactured. Accuracy and suitable orders for a physical circular-orbit source, resolution of its outgoing oscillations and a robust wide-domain preconditioner remain open.

## Revision

Use the same interface locations throughout, distinguish a phase proxy from resolution, attribute the observed high-mode improvement to layout, report the wide-domain failures and replace residual-only evidence with exact-reference errors for a stated source.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -Bu verify_all.py
```

[Output](verification_output.txt). 63 ten-component solves. Columns give the configuration, node counts, phase proxy, GMRES steps, residual and two errors against the analytic field. Small differences from floating-point libraries are possible.

## Sources

- https://arxiv.org/abs/2611.05259
- https://arxiv.org/abs/2611.16106
- https://arxiv.org/abs/2606.04998
- https://arxiv.org/abs/2608.07934
- https://arxiv.org/abs/2405.06120
- https://arxiv.org/abs/2111.06767
- https://github.com/sxs-collaboration/spectre
