# PC-10687 · A curvature test for separated HRT shape variations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010687/) · **Full solution**

The mixed shape Hessian equals a surface integral of the normal Jacobi curvature form plus transport terms. The resulting matrix inequality covers general smooth cuts and outward profiles in nonlinear geometries. A second representation separates out scalar reference propagation, which drops out for two probes on the same null ray. A minimum-radius barrier in AdS–Schwarzschild gives strict weakness of the test relative to pointwise NEC in every $d\ge3$.

The formulas concern differentiable HRT branches. The proof discusses switches where a pointwise Hessian does not exist. The comparison is geometric with unrestricted conserved Einstein stress. It makes no assertion that the counterexample admits a microscopic unitary completion.

Run `python3 verify.py` for exact local algebra checks. The global proof is analytic.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
