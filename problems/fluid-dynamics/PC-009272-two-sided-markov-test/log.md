# Research log for PC-9272

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Using an unsmoothed reference would introduce a trace error. Smoothing both paths at one scale eliminates it and gives a deterministic comparison on the subsequence of scales. Disintegrating on the full present field then gives the positive-conditional-mass criterion.

## Verification

The same spatial mollifier gives exactly zero initial difference at every common weak trace. The stress times gradient error has exponent 3σ−1, and Gronwall costs twice the integrated symmetric strain. The absolute derivative estimate also permits backward comparison. In each conditional fiber a Dirac law on either side suffices for the factorization, even if the chosen side differs between states.

## Scope

The extra strain condition is not derived from the thermal moment bound. The test does not presume a deterministic initial field or strong traces at conditioning times. It directly constrains any failure of the Markov property in the stated regularity range.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009272/)

[PC-009272, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/463.json) · [Eyink and Peng, Remark 4](https://arxiv.org/pdf/2409.13103) · [Mailybaev and Raibekas, discrete models](https://arxiv.org/abs/2207.06158) · [De Rosa, Inversi and Stefani](https://cvgmt.sns.it/media/doc/paper/5523/Weak-strong-Euler.pdf)

## Prior work on this problem

Eyink and Peng pose the Markov question in Remark 4. The previous [PC-9270 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/17068) on selection compares finite regularizations to a fixed reference path. This proof compares two limiting Euler paths smoothed at the same scale, using the exact shared weak trace. It applies separately on either side of a conditional law.
