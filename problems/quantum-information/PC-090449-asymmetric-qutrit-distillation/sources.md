# PC-090449 sources and reproduction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- [Chen and Đoković](https://arxiv.org/pdf/1602.04416) prove the obstruction through rank four and discuss a separate rank-five family. [Challenge #10786](https://github.com/OpenRSI-Foundation/physics-commons/issues/10786) concerns the ordering of the birank in that construction. Our argument does not use that construction.
- [Song, Chen and Wang](https://arxiv.org/abs/2509.21258), Example 11, [Lei et al.](https://arxiv.org/pdf/2608.03710), Propositions 5, 7 and Example 6, and [Titov #4191](https://github.com/OpenRSI-Foundation/physics-commons/issues/4191) treat the symmetric example. The one-copy proof here adapts Titov's [kernel minimization](https://github.com/DTitovAI/physics-commons-research/blob/335067c3a6b7ab07189a65a53ac236c01f34f243/pc-90449-separable-endpoints/proof.md) to unequal populations.
- [Julius A. Zeiss, Hexagon 2612.04883v1](https://hexagonmath.org/pdf/2612.04883v1), Theorem 1, Proposition 3 and Appendix H, gives the symmetric-support theorem and a broader sufficient test by random compression. The paper already reports the 56-copy bound at the symmetric point and the impossibility of eight-copy distillation there. [Open Quantum Problems E1](https://openquantumproblems.com/p/E1) also records those results. Here the new elements are the phase condition and balancing of a single pair, and rank-five examples outside every invertibly symmetrized support for which the original unfiltered observable test fails. The Gaussian method is credited to the earlier work. Neither the rank-five question in general nor an optimal copy count is claimed.
- The literature and the issue history were checked for asymmetric two-qutrit candidates. This is a limited priority comparison.

## Check

A remote single-CPU run of `python3 verify.py` printed `PASS 100 asymmetric rank-five examples, one-copy constants and 56-copy test`. The program uses exact rationals for the operator entries, determinants and finite-power comparison. The continuum theorem is analytic.

OpenAI Codex assisted with proof development, review of the cited material, writing and exact verification. Independent human review is not claimed.
