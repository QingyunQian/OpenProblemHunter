# PC-14981 · Directed incidence tables for the tears-of-the-heart unfolding

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014981/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A complete invariant in terms of subsets of the three-dimensional control germ. One presentation uses countably many incidence predicates on control space, including directed passages constrained to a window. The invariant is the collection of presentations. To test a pair it suffices to fix a single product basis on the first side and test membership of that table on the second side.

This is an infinite topological criterion. It makes no assertion of finite decidability or of completeness of the known numerical moduli. Run `python3 -B verify.py` for a finite directed-cycle illustration.

## Sources and scope

- [Ilyashenko, Kudryashov and Schurov](https://arxiv.org/pdf/1506.06797), Definitions 4–6, introduce the orbital and moderate equivalence setting and numerical moduli. We impose joint continuity in both directions as required by PC-14981.
- [Ilyashenko, Minkov and Shilin](https://arxiv.org/abs/2511.03062) derive additional numerical invariants from sparkling connections and perturbed progressions. Here local directed passages give a complete, potentially much larger invariant of the full parameter germ.

Text and data CC BY 4.0. Code Apache-2.0.
