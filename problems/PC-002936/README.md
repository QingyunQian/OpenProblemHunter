# PC-2936 · Thermal Clifford obstruction for short gates on the multiscale memory

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2936) · partial result

For the original BDL memory a gate with sufficiently small power-law dilation spread that implements a fixed logical unitary to vanishing error and returns the output syndrome close to Gibbs must be Clifford. The same holds under a sub-power budget on the relative entropy to Gibbs. In particular a logical T gate on one block has entanglement infidelity plus probability of a specified thermally rare syndrome event at least $1/96$.

The logical input may start with Gibbs syndromes. A truncated decoder gives a spatially local substitute for a dressed output Pauli, except on an event with probability $\exp(-\Omega(n^\xi))$ at equilibrium. The sparse embedding lets three correctable sets cover the data even at growing spread. A compressed commutator yields a gate error versus output disturbance tradeoff, with no assumption that individual syndromes are preserved.

This limits one gate route. It leaves open longer switches, operations with large thermal disturbance, other architectures and dynamics lacking a short local dilation. The proxy is a proof device, with no active recovery during the gate.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof with geometry cross-checked with GPT-6.3 Astra and remote finite checks. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Challenge #7263](https://github.com/OpenRSI-Foundation/physics-commons/issues/7263) clarifies the passive gate question. The history counting builds on [our earlier thermal writing argument](https://github.com/QingyunQian/OpenProblemHunter/blob/168541acdc74d29f23277c114adfffd44a4ab6b3/problems/PC-002935/proof.md). The geometric estimate is shared with our study of PC-2938. The thermal gate bound is the contribution here.

[BDL Sections 3–5](https://arxiv.org/pdf/2605.10943), [Bravyi and König](https://arxiv.org/abs/1206.1609), [Wang](https://zenodo.org/records/25305849), [intrinsic locality dimension](https://arxiv.org/abs/2605.31441).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
