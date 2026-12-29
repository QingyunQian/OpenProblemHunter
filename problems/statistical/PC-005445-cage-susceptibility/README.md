# PC-5445 · Contact-density calibration and a negative control for finite-time cage selection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5445) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12111#issuecomment-8175911124) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/dc5d32823ca102d2b9703843b68250d033b85692/problems/statistical/PC-005445-cage-susceptibility)

**Partial result.** I recomputed planted Mari–Kurchan statistics at local reduced density 5.10 along a sequence whose nominal density tends to 5.10. At d=4 the R=1 ratios at 192, 384 and 768 particles are 2.005, 1.969 and 2.013. At d=3 size drift remains visible. Even in a nonescaping Gaussian cage the same six-checkpoint cutoff produces a spurious dimension dependence.

Finite-time estimator diagnostics only. The size checks and a transport-independent acceptance formula address contact-density drift. They do not certify a converged caging plateau, select an unbiased escape rule or establish a comparison to the interacting mean-field prediction.

## Revision

Replaced the nominal-density pilot with a fixed-contact sequence, quantified residual size changes and tested cage selection on a known no-escape population.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3, NumPy, SciPy and g++ with C++17 support. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
python3 -B control.py
```

[Output](verification_output.txt). The first script recomputes the acceptance check, jackknife corrections, bootstrap intervals and paired lag comparisons from the archived arrays. Pass --simulate to it for trajectory replay. The second checks size differences and a known Gaussian cage.

## Sources

[Dynamics and fluctuations of minimally-structured glass formers](https://arxiv.org/abs/2312.07643) · [Annotated sources and scope](sources.md)
