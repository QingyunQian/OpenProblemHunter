# [PC-5308 · Relativistic generalization of the three-particle HALQCD potential method](https://openrsi.foundation/openrsi-physics/commons/p/PC-005308/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Smeared three-hadron scattering from the total band resolvent only

**Partial result.** Under the scattering hypotheses the box sequence controls a smeared amplitude of the total band Hamiltonian. No volume-uniform localization or limiting result for the separate pair and three-body kernels is proved.

Section 6 concerns total-band scattering only. Transferring either extracted HAL QCD potential from a box to infinite volume remains open.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt).

## Sources

- [Hansen and Sharpe, introductory discussion](https://arxiv.org/pdf/1901.00483) and [Three-particle scattering amplitudes from lattice QCD](https://arxiv.org/abs/2601.04147) give the context.
- [Multi-particle NBS asymptotics](https://arxiv.org/pdf/1303.2210) and [energy-independent potentials above inelastic thresholds](https://arxiv.org/pdf/1212.4896) develop the earlier framework with nonrelativistic restrictions in the multiparticle case.
- [HAL QCD at nonzero total momentum](https://arxiv.org/pdf/2112.00929) and [interaction potentials for moving pairs](https://arxiv.org/pdf/2301.06038) treat the moving-frame issue.
- [Lattice Haag–Ruelle scattering theory](https://arxiv.org/pdf/1412.2970) supplies the packet theorem and almost-local operators. [Patella and Tantalo](https://arxiv.org/pdf/2407.02069) and [Scattering asymptotic conditions in Euclidean relativistic quantum theory](https://arxiv.org/pdf/1512.03651) give related direct Euclidean scattering methods.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9854#issuecomment-8119394964) · [Revised argument](proof.md)
