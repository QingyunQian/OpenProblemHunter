# [PC-6163 · Completeness of the Theorem 11 and Theorem 16 non-Shannon families for {cd}{ab}{z} n-copy polymatroids](https://openrsi.foundation/openrsi-physics/commons/p/PC-006163/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Sufficiency of both five-variable inequality families by explicit n-copy ranks

**Claim** · full solution

Yes, the stated inequalities suffice at every finite n. In the two nontrivial negative Ingleton cases I construct the enlarged rank using a truncated Pascal sum or a one-dimensional sum indexed by the number of occupied blocks less a single indicator. Together with the known necessity results this gives the exact projection, including the boundary and all real polymatroids.

The extension matches the two prescribed restrictions and makes the indicated blocks independent over ab. This characterizes the specified copy construction, without asserting that its cone is the full almost-entropic region or that the constructed extensions are entropic.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12 with its standard library for the checks and SymPy 1.14.0 for preliminary coordinate algebra. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [E. P. Csirmaz and L. Csirmaz, Information Inequalities for Five Random Variables](https://arxiv.org/pdf/2512.23316), Definition 2, Lemmas 7 and 9, Sections 5–7 and Theorems 11 and 16. These supply the question, the coordinate approach and necessity.
- [L. Csirmaz, Exploring the entropic region](https://arxiv.org/pdf/2509.12439), Claim 21, for the standard four-element linear rank cone.
- [Yeo, Irredundancy and Extremal Staircases in Five-Variable Information Inequalities](https://hexagonmath.org/2612.07371v1), on the separate question of irredundancy inside the relaxation.

Text and data CC BY 4.0. Code Apache-2.0.
