# PC-4928 · Separating shear splitting from the common curvature of the superconducting onset in Sr2RuO4

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Small-strain T_c response to [100] loading in Sr₂RuO₄](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4928)

**Full solution**. Low-strain instability models and identifiability from the cusp, curvature and direct shear bounds. Includes a test of the weaker diagonal-loading curvature.

A gapped pairing channel mixed by symmetric strain generates positive curvature without a cusp. The same mechanism works with either one or two leading components and arbitrarily small pure-shear slopes. A curvature difference identity and a finite-resolution construction specify how to distinguish this explanation using diagonal loading and biased shear.

These are existence and discrimination results within analytic Ginzburg-Landau theory. The inputs do not identify the order parameter or establish the microscopic interaction. I do not fit an ultrasound anomaly or the full high-strain phase diagram.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
