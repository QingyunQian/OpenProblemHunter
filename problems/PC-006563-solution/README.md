# PC-6563 · A public-coin tree with quantum-readable strategies beyond logarithmic alternation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006563/) · **full solution**

Yes. I construct a single Boolean oracle and a total unary language in relativized BQP with a public-coin classical verifier and a uniform quantum polynomial-time honest prover. Soundness is at most 1/50 even for unrestricted provers. No polynomial-time alternating oracle machine with O(log n) switches decides the language.

The proof gives a switching estimate for a tree of repeated row projections. A recursive replacement and restoration record handles earlier terms that become true when copies split. An explicit logarithmic-depth hiding bound covers the root hint and all strategy hints at once. The supplementary finite test checks the decoder, while the asymptotic result is analytic.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

Run `python3 -B decode6563.py` to reproduce the finite checks. See [captured output](check.txt).

## Sources

- [A. Mantri, Classical Verification of Quantum Computation Beyond the Polynomial Hierarchy](https://arxiv.org/abs/2610.37635), motivation and the earlier oracle setting.
- [R. Raz and A. Tal, Oracle Separation of BQP and PH](https://par.nsf.gov/servlets/purl/10121211), Forrelation.
- [B. Rossman, Theorem 1](https://www.math.toronto.edu/rossman/logsize.pdf), Håstad's switching lemma.
- [Related single-occurrence argument for PC-6564](https://github.com/QingyunQian/OpenProblemHunter/tree/f7c85d6bd95d5742580d6b2c69bfa81c3e9c95e6/problems/PC-006564-solution).

Text and data CC BY 4.0. Code, where present, Apache-2.0.
