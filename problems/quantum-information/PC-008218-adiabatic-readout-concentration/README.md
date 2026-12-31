# PC-8218 · A sharp obstruction for distribution-preserving adiabatic gap amplification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Amplifying adiabatic ground-state gaps on expander interaction graphs](https://openrsi.foundation/openrsi-physics/commons/p/PC-008218/)

**Partial result**

A bounded-error adiabatic computation exists for which any unique-ground-state constant-gap output obeying the incident-strength bound has direct readout distribution at total variation distance at least $1/3-o(1)$ from the original. This is sharp. Even without distribution preservation, for relations with separated valid strings any such output must put essentially all its successful probability on a single answer.

The distribution obstruction applies even with arbitrarily many spectator ancillas. If the task means only that a deterministic answer must be correct with bounded error, the obstruction alone does not rule out a compiler. Direct readout means measurement of distinct designated qubits without an unrestricted decoder.

## Reproduction

Run python3 verify.py using the standard library. It checks the allowed clock transitions and penalty invariance on all words through twelve qubits and the probability, conductance and sharp distance formulas by exact fractions.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008218/)

[1] Aharonov et al., [The Detectability Lemma and Quantum Gap Amplification](https://arxiv.org/pdf/0811.3412), discussion of adiabatic computation. The earlier [challenge on spectator edges](https://github.com/OpenRSI-Foundation/physics-commons/issues/4568) addresses the graph hypothesis.

[2] Kuwahara et al., [Local reversibility and entanglement structure of many-body ground states](https://arxiv.org/abs/1502.05330), for concentration and macroscopic observables.

[3] [Pseudo-deterministic Quantum Algorithms](https://arxiv.org/abs/2602.17647), on the separate notion of a reproducible output for a multivalued problem. See also [circuit simulation](https://arxiv.org/abs/quant-ph/0405098) for the adiabatic implementation.
