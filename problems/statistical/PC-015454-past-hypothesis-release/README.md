# PC-15454 · Conditional entropy transfer and preparation bounds independent of the failure set

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015454/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13438#issuecomment-8203472202) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/91917f38d786b41c4d92032541da5bfe7c23bfda/problems/statistical/PC-015454-past-hypothesis-release)

**Partial result.** A boundary-layer test bounds projection bias using one bath slice and tangent growth. For coupled oscillators, an explicit disk-containment condition gives exact uniformity even with nonzero mixing.

Conditional transfer only. Equation (1) restates conditional failure. The cosmological premise alone gives no estimate here of compatible volumes.

Winsberg motivates the projection question. The chi-square extremum (2) is known from Jiang and Guan and De Bock. The additional results concern its Hamiltonian interpretation, the preparation examples and a stability bound that needs no information about the failure basin.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SymPy for the earlier volume and dynamics checks in [check.txt](check.txt). Section 5 is analytic. Its disk bound follows directly by inclusion.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015454/)

- [Winsberg, Can Conditioning on the “Past Hypothesis” Militate Against the Reversibility Objections?](https://winsberg.net/papers/conditionalizing-past-hypothesis-2004.pdf), especially pp. 501–502 on Principle 3 and subsystem projection.
- [Thermodynamic Asymmetry in Time, Stanford Encyclopedia of Philosophy, Summer 2026](https://plato.stanford.edu/archives/sum2026/entries/time-thermo/), discussion of subsystem objections to the Past Hypothesis.

[Jiang and Guan, Proposition 5](https://optimization-online.org/wp-content/uploads/2013/09/4044.pdf) · [De Bock, Eq. (3)](https://arxiv.org/pdf/2605.30091).

Text and data CC BY 4.0. Code Apache-2.0.
