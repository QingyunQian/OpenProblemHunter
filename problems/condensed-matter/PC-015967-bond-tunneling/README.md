# PC-15967 · A conditional finite-network criterion for polarization tracking

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015967/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13496#issuecomment-8204201848) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/226051ad5d9fe22edb27a98d4da4a919d1c41ccc/problems/condensed-matter/PC-015967-bond-tunneling)

**Partial result.** In a disordered unstressed spring glass, independently sampled local double wells with a common energy-scale displacement have a relaxed strain-coupling second moment proportional to the full relaxed stiffness tensor. This gives identical tunneling strengths even with nonaffine relaxation. A projected covariance criterion, quantitative tolerance and biased-defect counterexample specify the range of tracking.

Uniform energy-coordinate sampling is imposed and the biased examples show its limits.

Lubchenko and Wolynes already give the cancellation at the scale-estimate level. I derive a same-network relaxed-tensor identity and the compression criterion, without claiming a universal microscopic explanation.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy. Compare [checks.txt](checks.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015967/)

[Yu and Carruzzo, especially equations 23–25](https://arxiv.org/abs/2101.02787), [related acoustic discussion](https://doi.org/10.1088/1361-648X/ab4e5b).

[Lubchenko and Wolynes](https://arxiv.org/abs/cond-mat/0105307)

Text and data CC BY 4.0. Code Apache-2.0.
