# PC-15715 · An elastic packet model with a derived escape temperature

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015715/) · Full solution

A shear transformation that sends signed stress packets into rapidly mixed local modes yields the SGR exponential rate in a many-mode limit. The source is the squared elastic propagator convolved with the rate of released work. Local damping and exchange fix the decay and spatial response. Finite-mode cutoffs and a mixture test identify failures of the scalar approximation.

A specified stochastic soft solid with fast internal mixing and bounded drive, not a universal property of athermal elastic kicks. The attempt mechanism and mixing limit are explicit. A yield-activity field alone does not close the energy injection.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

[Fielding, Cates and Sollich](https://arxiv.org/abs/0812.3300), [Nicolas, Martens and Barrat](https://arxiv.org/abs/1401.6340), [thermodynamic interpretation](https://doi.org/10.1103/PhysRevE.85.031127).

Text and data CC BY 4.0. Code Apache-2.0.
