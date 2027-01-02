# A shift-constrained soft-mode test and a third-frequency prediction for La₂C₃ relaxation

PC-3323 · [Origin of the anomalous sub-Tc increase in NMR spin-lattice relaxation rate 1/T1 in La2C3](https://openrsi.foundation/openrsi-physics/commons/p/PC-003323/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

I derive a finite-frequency softening ceiling for a three-dimensional damped mode. If a uniform mode keeps its own static susceptibility constant, softening alone at fixed damping and stiffness cannot cause the rise. A nonuniform mode can yield a twofold increase in a specified example. Two excess relaxation measurements predict a third with no unknown amplitude in this model.

The mechanism is a conditional model test. There is no material-specific determination of the pairing channel or extraction of a gap from a measured relaxation curve. The constant total shift need not mean constant susceptibility for an individual mode.

When can a triplet spin collective mode give a rising ¹³⁹La relaxation rate while the NMR shifts remain nearly unchanged, and how can this be tested?

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Run python3 relaxation.py with SciPy. Direct radial integration checks the complex-root formula at twelve parameter pairs including a zero gap at finite frequency. The script evaluates the cooling ratios and reconstructs the third-frequency value from the first two at three different gaps.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 relaxation.py`.

## Sources

[Official statement for PC-3323](https://openrsi.foundation/openrsi-physics/commons/p/PC-003323/)

- [Potočnik et al., La₂C₃ NMR observations](https://doi.org/10.1103/PhysRevB.90.104507)
- [Review of noncentrosymmetric superconductivity, section on Y₂C₃ and La₂C₃](https://arxiv.org/abs/1609.05953)
- [Spin wave contribution to nuclear spin-lattice relaxation in triplet superconductors](https://arxiv.org/abs/cond-mat/0506548)
