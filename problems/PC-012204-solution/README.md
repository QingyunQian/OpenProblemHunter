# PC-12204 · P = NP and BQP = EXP with one Boolean oracle allowing exponential-length queries

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012204/) · **full solution**

Yes. I construct a single Boolean oracle O with P^O = NP^O and BQP^O = EXP^O. The deterministic machine encoded in a row of parameter t may use 2^t steps and may query its own row or later rows, directly or through bounded nondeterministic tests. The oracle can itself be decided in deterministic space O(2^n) for address length n, with quantum reading at length O(t log(t+2)). With longer polynomial query lengths one can achieve space O(2^(n^α)) for any prescribed constant α > 0, choosing a separate oracle for each α.

A relative comparison lets us prescribe the hidden answers under successive changes of product law, while retaining positive probability for all earlier correctness events together. Full exponential-time transcripts and recursive NP answers have depth O(log t) and log size 2^O(t) as tests of the raw bits. Compactness gives one assignment satisfying all the events. The additional proof in effective.md fixes whole rows permanently by maximizing an approximate joint probability. The comparison estimate certifies existence of a good row. Bounded independence makes the search fit the stated space even though future queries can be exponentially long. There is no time-efficiency claim for computing the oracle.

[Proof](proof.md) · [Computable version](effective.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

* [AIK] S. Aaronson, D. Ingram and W. Kretschmer, [The Acrobatics of BQP](https://arxiv.org/abs/2111.10409), Section 6.1, including the discussion of Heller and of Beigel–Maciel's parity analogue.
* [GLM] E. Goldin, A. Lombardi and T. Morimae, [Quantum Advantage has Few Complexity Implications](https://arxiv.org/abs/2611.05303), Theorem 4.1, for the PSPACE benchmark.
* [RT] R. Raz and A. Tal, [Oracle Separation of BQP and PH](https://par.nsf.gov/servlets/purl/10121211), Forrelation approach.
* [H] J. Håstad's switching lemma as in Theorem 1 of B. Rossman's [notes](https://www.math.toronto.edu/rossman/logsize.pdf).
* [Q] Q. Qian, [Relative comparison at fixed depth](https://github.com/QingyunQian/OpenProblemHunter/blob/134e32f2289be7777b0b46f3a9b76053b8615e67/problems/PC-012203-solution/proof.md), Sections 1–2. The proof here gives the different depth and precision estimates needed for exponential time.
* P. Harsha and S. Srinivasan, [On Polynomial Approximations to AC⁰](https://arxiv.org/abs/1604.08121), Corollary 14 for the effective construction.
* M. Braverman, [Poly-logarithmic independence fools AC⁰ circuits](https://www.cs.utoronto.ca/~mbraverm/Papers/FoolAC0v7.pdf), Main Theorem for the wider variant.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
