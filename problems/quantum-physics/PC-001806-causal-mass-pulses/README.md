# PC-1806 · Reference-sensitive mass pulses for massive real scalars under a weak-probe scaling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001806/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14108#issuecomment-8209459555) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c20b70eb4146f4f0c7fd10965f62dfb06ab86ca0/problems/quantum-physics/PC-001806-causal-mass-pulses)

**Partial result.** For the specified massive scalar probes the unread channel is phase independent but individual outcome probabilities have spread equal to the modulus of the branch overlap under relative rephasing. The CSL limit uses an explicitly scaled intensity and coupling.

Partial model only. The Hadamard reference is free input. The massless coupling vanishes, Dirac matter is not covered and requirement (iii) is addressed only under the stated c-dependent scaling.

Building on the cited causal measurement literature, I make the calibration dependence explicit and restrict the field and parameter claims.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py using NumPy and SciPy. See [recomputed output](check.txt). These illustrative checks do not establish a general field-theory limit.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-001806/)

[Juárez-Aubry, Kay and Sudarsky](https://arxiv.org/abs/1708.09371) · [Fewster and Verch](https://arxiv.org/abs/1810.06512) · [Verch, Theorem 3.6](https://arxiv.org/pdf/funct-an/9609004) · [Benavides Navarro and Minguzzi](https://arxiv.org/abs/1108.5120) · [Gordon et al.](https://arxiv.org/pdf/astro-ph/0009131) · [Collapse test context](https://arxiv.org/abs/2203.04231) · [Semiclassical gravity context](https://arxiv.org/abs/2506.17149)

Text and data CC BY 4.0. Code Apache-2.0.
