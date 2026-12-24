# PC-2500 · A microscopic drag model with a 63 meV optical crossover and less than 0.09 percent slope variation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Slope invariance across low-temperature unconventional and high-temperature phonon T-linear resistivity regimes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2500)

**Full solution**. The existence question for a transport theory. I give a kinetic realization with explicit momentum exchange, a crossover, an analytic curvature and a stability bound. It is a possible mechanism, not a material identification.

Ten electronic scales plus one optical scale suffice. From 7 to 700 K the optical share increases from below one part in a million to 91.39 percent and crosses half near 245 K. The total slope differs from a constant by less than 0.087 percent throughout. An exact identity between Fermi and Bose occupation variances explains the cancellation.

This is an engineered Boltzmann model. The neutral fermions are electronic spin excitations in a fractionalized sector. Their proposed spectrum and weights are falsifiable extra assumptions. No measurement in Bi-2201 is used to infer their existence. The residual slope is relative to the inelastic scale.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
