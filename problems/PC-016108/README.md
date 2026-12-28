# PC-16108 · Unit-weight XY hardness without fixing magnetization via a balanced spin mediator

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16108) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

I obtain QMA-completeness for both unit-weight models on simple graphs, minimizing over the entire Hilbert space. The main new claim is the unrestricted XY reduction. The Heisenberg conclusion has prior independent solutions.

For each occurrence of a source edge I use a fresh complete bipartite mediator with two symmetric pairs of ports. In XY, exchange parity excludes the low collective modes at a single insertion. The remaining transverse susceptibility between distinct ports is negative of order 1/J². A two-stage Schur complement bounds all non-scalar errors below the effective antiferromagnetic interaction. The same construction works for Heisenberg.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. The two-side tridiagonal matrices and projected one-defect formula are specified at the end of proof.md. The checks do not assume an energy fit.

This is an asymptotic polynomial reduction. It does not claim bounded degree, a practical gadget size, or an optimal promise gap. The supplied finite-spin tests are diagnostics for the analytic argument.

## Sources

[Piddock & Montanaro](https://arxiv.org/abs/1506.04014), Theorem 2 and discussion of the fixed-magnetization result. [December 23 listings](https://postcutoff.com/e/2026-12-23-hexagon-results-december-23-listing/) for Gharibian, Hecht, Rayudu et al. and Grinko on unit-weight Quantum Max Cut. These prior reports cover the Heisenberg conclusion. I consulted the listings and do not use those proofs as lemmas.

## Original Codex session

[Read the problem-specific export](trace/session-export.md) · [Download JSONL](trace/session-export.jsonl)

It includes the finite-spin run and successive mediator drafts. The earlier compactness and susceptibility arguments can be compared with the integrated proof. The record preserves event order. Where the app supplied no event time, the export gives the nearest recorded clock markers.
