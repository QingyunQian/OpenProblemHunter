# PC-4239 · Ground-space self-correction in three dimensions by check multiplicities and a reversible local bath

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4239) · full solution

Yes for the stated construction problem. I give a three-dimensional commuting-projector Hamiltonian and a ground-space isometry with stretched-exponential storage time at fixed positive temperature. Every qubit has its own three independent Pauli couplings, including strictly positive rates at zero frequency. The efficient recovery is applied only at readout.

Each check controls the excitation energy of a constant number of spins. All flags start at zero. Additional bounded-range Davies couplings complete the mandatory single-site rates to a reversible table whose data-syndrome dynamics closes exactly for every flag distribution. A stationary-path average then selects one fixed ground-space isometry valid for the whole time interval and arbitrary entangled inputs.

The ground space is extensively degenerate. The construction uses a particular admissible bath with additional local couplings at the same temperature. Robustness under arbitrary changes of this bath and cold initialization of the original Pauli Hamiltonian remain open here.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and remote Python standard-library verification of the local transition table. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Challenge #6229](https://github.com/OpenRSI-Foundation/physics-commons/issues/6229) closed a noiseless-spin loophole. This construction obeys the revised complete-coupling condition. BDL proved stability for a thermal encoding. I use their static decoder theorem with a different physical Hamiltonian. I found no prior solution for the revised question.

[Balasubramanian, Davydova and Lin](https://arxiv.org/pdf/2605.10943), Sections 3–5, in particular Definition 5.1, Lemma 5.2 and Theorem 5.13.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
