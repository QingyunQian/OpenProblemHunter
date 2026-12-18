# Exact replica block recursion and contracting disorder bound in 3D (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2972](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2972) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result.** This submission implements (1) an exact, exponentially large replicated-block Laurent recursion (with **no** truncation or projection, hence not a controlled coarse-graining), and (2) an explicit strong-field ($h = 10$, $d = 3$, $\beta \ge 1$) disagreement-percolation uniqueness certificate yielding a single deterministic overlap $q_* = \mathbb{E}_J[\mu_J(\sigma_0)^2]$.

**Relation to prior literature & limitations.** Strong-field uniqueness and correlation decay for Gibbs fields with random unbounded couplings already follow from the disagreement-percolation framework of **van den Berg & Maes (1994)** and **Gielis & Maes (1995)**. The additions here are the explicit parity-bipartite finite-field contraction constant $\rho = 40 e^{-25/6} \approx 0.620$, the exact replicated-block Laurent polynomial bookkeeping, and the explicit center-site overlap error bound $(24/5)\rho^k$. The error control certifies only the **replica-symmetric (unique-state)** outcome at $h = 10$ and **cannot** produce or certify a replica-symmetry-broken (RSB) outcome.

## Sources and relation to previous results

No earlier submission found on PC-2972. Builds directly on disagreement percolation for unbounded-disorder Gibbs fields:
- J. van den Berg and C. Maes, *Disagreement percolation in the study of Markov fields*, Ann. Probab. **22**(2), 749–763 (1994).
- G. Gielis and C. Maes, *The uniqueness regime of Gibbs fields with unbounded disorder*, J. Stat. Phys. **81**, 829–835 (1995).
- [Edwards–Anderson background](https://arxiv.org/abs/1305.5122), [disagreement percolation review](https://arxiv.org/abs/2308.13375).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision relabeled the submission as a partial result and added explicit attribution to van den Berg & Maes (1994) and Gielis & Maes (1995).

Run `python3 -O check.py` with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
