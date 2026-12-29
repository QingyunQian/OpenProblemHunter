# PC-15087 · An obstruction to reconstructing the polarized WW trace from dipole data alone

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15087) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11333#issuecomment-8162286899) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-015087-smallx-gluon-helicity-sla-saturation)

**Partial result.** A pair of smooth tangent-insertion matrix families has identical dipoles at every separation and opposite derivative-quadrupole signals. The obstruction persists under repeated color blocks and a common rotation average.

An algebraic test of trace-only closure. It does not derive the polarized small-x kernels or decide dilute or saturated evolution for dynamical QCD targets.

## Revision

Withdrew the unsupported coupled system and numerical saturation claim. Replaced them by a trace-level result requiring no missing evolution equations.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B traces.py
```

[Output](verification_output.txt). Exact SU(2) products check unitarity, tangency, the common dipoles and both signs of the WW value.

## Sources

- https://arxiv.org/abs/2504.12979
- https://arxiv.org/abs/2104.11765
- https://arxiv.org/abs/2204.11898
- https://arxiv.org/abs/1910.04268
- https://arxiv.org/abs/2304.06161
- https://arxiv.org/abs/2611.25401
- https://arxiv.org/abs/2610.26004
- https://arxiv.org/abs/2607.12554
- https://arxiv.org/abs/1409.5131
