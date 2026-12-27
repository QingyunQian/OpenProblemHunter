# PC-15290 · NEXP-completeness for explicitly local Hamiltonians and unrestricted two-qubit paths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015290/) · **full solution**

The stated exponential-length, inverse-exponential-gap problem is NEXP-complete under polynomial-time many-one reductions. A local distance-two code isolates two witness blocks and two switches under compression of arbitrary two-qubit gates. A history with exponentially small tail amplitude permits verification using explicitly listed constant-local terms.

The path has no partition restriction. I give the code and its physical two-qubit controls, a displacement estimate for preparing the history, a NO argument tracking leakage over every gate, rational rounding bounds and the NEXP upper bound. Hardness is for a fixed constant locality, without optimizing that constant.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Gharibian and Sikora, Ground state connectivity of local Hamiltonians](https://arxiv.org/abs/1409.3182).
- [Gharibian and Rudolph, §§4, 7 and Appendices A–B](https://arxiv.org/abs/2206.05243) for short pulses and the prior sparse separable variant.
- [Pereszlényi, Theorem 1.1 and §3](https://arxiv.org/abs/1205.2761) for the perfect-completeness two-proof verifier.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
