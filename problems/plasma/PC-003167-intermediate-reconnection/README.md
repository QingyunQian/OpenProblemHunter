# PC-3167 · Tearing and net-flux tests beyond the known Hall entry criterion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003167/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14098#issuecomment-8209453836) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8d42e08a260b26cd94e961fba8926daf81149ea3/problems/plasma/PC-003167-intermediate-reconnection)

**Partial result.** The intermediate Hall onset is the established Malyshkin–Zweibel condition. I distinguish the tearing frequency window and the voltage that transfers flux from the one that depletes a reservoir.

No upstream-only rate scaling after Hall entry. Additional electron-layer closure is required.

I correct the prior reference to Eq. (83) and the text after (84), limit the new claims to tearing and connectivity tests and identify the missing rate inputs.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-003167/)

[Ji et al., coupling regimes and open multiscale problem](https://arxiv.org/pdf/2202.09004), [Malyshkin and Zweibel, Sec. 4 and Eq. 72](https://arxiv.org/pdf/1105.1559), [Pucci et al., tearing with friction](https://arxiv.org/pdf/2006.03957), [Jara-Almonte et al., kinetic results](https://w3.pppl.gov/~hji/paper/Jara-Almonte19.pdf), [Wang et al., three-fluid equations and parameter scan](https://arxiv.org/html/2602.23683v2).

Text and data CC BY 4.0. Code Apache-2.0.
