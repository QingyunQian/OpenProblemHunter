# [PC-5289 · Importance sampling for finite-density active-matter DMFT at infinite persistence](https://openrsi.foundation/openrsi-physics/commons/p/PC-005289/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A first-collision sampler for all three persistent active DMFT kernels at finite density

**Claim** · full solution

An exact Gaussian shift conditional on the first free penetration removes the late-collision rarity, with one nonnegative trajectory weight and a second-moment bound under time refinement. For one-sided harmonic repulsion at scaled density 3 and time 8, the lag-one force kernel is 0.2541 (between-run standard error 0.0036 on 160 intervals) versus 0.2021 at first dilute order. Independent updates of the averaged solution by a different proposal have relative residuals 0.56%, 0.98% and 0.47% for stiffness, correlation and response.

The identity is exact for a prescribed discrete bath. The finite-density solution is statistical on a finite time window with an unoverlapped start, a finite spring and infinite persistence. Hard spheres are an independent dilute check. No hard-wall extrapolation of the dense data, infinite-time convergence or glass-transition claim is made.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12, NumPy 2.2.6, SciPy 1.15.3 and g++ 13.3 with C++17 on Linux. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [Arnoulx de Pirey, Manacorda, van Wijland and Zamponi, Eqs. (23)–(32), (39)–(40), (54)](https://arxiv.org/pdf/2108.02407) for the model, equations, dilute solution and sampling question.
- [Arnoulx de Pirey, hard-wall mapping](https://arxiv.org/abs/2402.05091) for the related boundary problem.
- [Huang, PC-3914](https://github.com/OpenRSI-Foundation/physics-commons/issues/6968) and [its proof, Section 2](https://github.com/xiaohuang-6/pc-3914-active-glass-transition/blob/db7659df7e663fbb6a75b971c79c7e1aee3bcb08/proof.md) for prior use of a Gaussian tilt at finite persistence.

Text and data CC BY 4.0. Code Apache-2.0.
