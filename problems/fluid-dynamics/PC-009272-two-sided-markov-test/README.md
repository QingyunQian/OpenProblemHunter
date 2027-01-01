# PC-9272 · A state-dependent two-sided test for memory in thermal Euler limits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Markov property of the inviscid fluctuating-fluid path law](https://openrsi.foundation/openrsi-physics/commons/p/PC-009272/)

**Partial result**

In the range p,r≥3 and σ>1/3, the Markov identity holds if almost every present field has positive conditional probability of passing a subsequential mollified-strain bound on either the past or future. The selected side can vary with the state. A variant uses a stress-decay and derivative-growth gap.

The extra strain condition is not derived from the thermal moment bound. The test does not presume a deterministic initial field or strong traces at conditioning times. It directly constrains any failure of the Markov property in the stated regularity range.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009272/)

[PC-009272, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/463.json) · [Eyink and Peng, Remark 4](https://arxiv.org/pdf/2409.13103) · [Mailybaev and Raibekas, discrete models](https://arxiv.org/abs/2207.06158) · [De Rosa, Inversi and Stefani](https://cvgmt.sns.it/media/doc/paper/5523/Weak-strong-Euler.pdf)

## Prior work on this problem

Eyink and Peng pose the Markov question in Remark 4. The previous [PC-9270 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/17068) on selection compares finite regularizations to a fixed reference path. This proof compares two limiting Euler paths smoothed at the same scale, using the exact shared weak trace. It applies separately on either side of a conditional law.
