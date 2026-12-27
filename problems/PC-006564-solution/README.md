# PC-6564 · A width-preserving projection switch and a matching linear-in-height alternation lower bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006564/) · **full solution**

Yes. For each admissible unbounded height function there is a single valid leaf assignment such that every polynomial-time alternating oracle decider has a sequence of unary inputs of diverging heights on which the maximum number of switches is at least a positive machine-dependent constant times the height. At full height this is logarithmic.

The switch records one entire canonical path as the lexicographically first satisfied conjunction in an auxiliary ordered DNF. It keeps the width bound unchanged with a batch length independent of the stage. This permits a linear number of switches in the height. A finite check of the path encoding is included as a supplement.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

Optional path check with [paths6564.py](paths6564.py) and [output](check.txt).

## Sources

- [Atul Mantri, Classical Verification of Quantum Computation Beyond the Polynomial Hierarchy](https://arxiv.org/abs/2610.37635), Sections 1.1, 4, 6 and 7. The proof uses the original projection distribution and first-satisfied-term rank method and develops a new path encoding and quantitative depth reduction.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
