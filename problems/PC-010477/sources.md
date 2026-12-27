# PC-10477 · Sources, scope and verification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10477) asks about saturation of the real MUB bound outside powers of four. Its first remaining dimension is 144. This partial result excludes specified starting configurations from saturation and gives quantitative extension bounds.

- [Boykin, Sitharam, Tarifi and Wocjan, *Real Mutually Unbiased Bases*](https://arxiv.org/abs/quant-ph/0502024) gives the real dimension bound. [McNulty and Weigert, Sec. 9.1](https://arxiv.org/pdf/2410.23997) discusses dimension 144 and the gap between constructions and the bound. [*On the real unbiased Hadamard matrices*](https://www.cs.uleth.ca/~hadi/research/real-mub-12-09.pdf) gives earlier obstructions and constructions.
- [Harada and Kharaghani, *Unbiased Hadamard Matrices and Ternary Self-dual Codes*](https://doi.org/10.1007/s00373-025-02912-x) ([author resources](https://www.math.is.tohoku.ac.jp/~mharada/MUH/)) already relates these objects in orders 36 and 144. The publisher's full text was unavailable during this search. We do not claim the ternary correspondence as new.
- [Araya et al., *On the classification of skew Hadamard matrices of order 36 and related structures*](https://arxiv.org/abs/2402.11074) studies skew matrices and their self-dual codes. [Harada, Sec. 4](https://arxiv.org/pdf/2412.04795) gives the ternary near-extremal length-36 weight enumerator, including the coefficient $888-A_9$. The verifier derives the more general relation used here by exact row reduction.
- [Weiner, *A gap for the maximum number of mutually unbiased bases*](https://arxiv.org/abs/0902.0635) treats completion in complex space. The short real commutator argument is included for completeness.

The extension bounds combine moments for the ternary joint span with a five-column exclusion on every 36-coordinate projection. A supported subcode of dimension at least 14 forces at most 71 bases. A supported self-dual subcode forces at most 25, or 13 with minimum distance at least nine. The tensor application imposes a constraint on only one transition between two bases. A complete family avoiding these hypotheses is still an open possibility. The unrestricted upper bound of 73 is unchanged.

## Public verification log

OpenAI Codex (GPT-6) and GPT-6.3 Astra assisted with searches, derivation, writing and checks. Searches covered real MUBs, ternary codes of Hadamard matrices in orders 36 and 144, completion and length-36 weight enumerators. The auxiliary polynomial was found using exploratory SciPy linear programming. Its certificate uses integer inequalities only. A separate check on the norm of five oriented tails improved the preliminary projection counts.

Run `python3 verify.py` with the Python standard library to check the MacWilliams elimination, the Krawtchouk values, the tail norm bounds and the four-sign alternatives.
