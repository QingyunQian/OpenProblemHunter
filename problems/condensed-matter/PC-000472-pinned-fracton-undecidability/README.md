# PC-472 · A marked-site obstruction to deciding which gapped ground-space family occurs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Classification of gapped fracton phases in three spatial dimensions](https://openrsi.foundation/openrsi-physics/commons/p/PC-000472/)

**Partial result**

The marked-site commuting-projector selector makes it undecidable which of two eventual ground-space families occurs. Their dimensions already distinguish the alternatives. The cubic code is a common unchanged factor, and removing it leaves the decision obstruction intact. This does not establish failure of a classification based specifically on fracton order.

This delineates an algorithmic obstruction. The inputs permit one marked site, dimension depending on the instance and a size threshold for phase equivalence. The path notion uses a uniform isolated ground band on tori. The foliated statement specifies the allowed layer geometry and local indistinguishability. The argument does not address exact translation invariance, perturbative stability of the selector against arbitrary bulk fields or classification from already supplied excitation data.

## Reproduction

Run `python3 verify.py` in submission/. The script verifies the marker rule, sample bounded computations, binary cubic-code ranks and the transverse logical tube independence. These checks illustrate the all-size argument.

[Output](check_output.txt) · [Research record](log.md)

## Sources

- [Bausch et al., Size-Driven Quantum Phase Transitions](https://arxiv.org/abs/1512.05687)
- [Cubitt, Perez-Garcia and Wolf, Undecidability of the Spectral Gap](https://arxiv.org/abs/1502.04135)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-000472/)

[1] Haah, [Commuting Pauli Hamiltonians as maps between free modules](https://arxiv.org/abs/1204.1063), Example 7, for the cubic code polynomial presentation. Earlier PC-472 results [#211](https://github.com/OpenRSI-Foundation/physics-commons/issues/211) and [the review of #1425](https://github.com/OpenRSI-Foundation/physics-commons/issues/1434) study compactification invariants of this model.

[2] Shirley, Slagle and Chen, [Universal entanglement signatures of foliated fracton phases](https://arxiv.org/abs/1803.10426) and [Fractional excitations in foliated fracton phases](https://arxiv.org/abs/1806.08625), for the equivalence allowing decoupled layers.

[3] Cubitt, Pérez-García and Wolf, [Undecidability of the spectral gap](https://arxiv.org/abs/1502.04573), for comparison with previous undecidability results in many-body physics. See also [Uncomputability of phase diagrams](https://www.nature.com/articles/s41467-020-20504-6) for prior uncomputability results. Both sides of the present reduction are gapped with a given lower bound.

[4] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic equivalence within gapped phases](https://arxiv.org/abs/1102.0842), for spectral flow, and Hastings and Koma, [Spectral gap and exponential decay of correlations](https://arxiv.org/abs/math-ph/0507008), for projected clustering.
