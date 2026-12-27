# [PC-5308 · Relativistic generalization of the three-particle HALQCD potential method](https://openrsi.foundation/openrsi-physics/commons/p/PC-005308/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Relativistic three-hadron NBS kernels and a finite-volume resolvent scattering equation

**Claim** · full solution

I derive an inhomogeneous scattering equation taking the moving-pair and subtracted three-body kernels, NBS metric and channel injection as inputs. A fixed-resolution sequence of box solves converges under the stated local-regulator and scattering hypotheses without extrapolating the range of a potential. An interacting separable model tests the connected on-shell amplitude and its change when either kernel is removed.

This uses a new extraction at each volume, with packet and volume limits before removal of energy smearing. No locality or volume independence of individual projected kernels is assumed or proved. The result is a formulation under explicit spectral and regulator hypotheses, without numerical QCD data or a precision claim about a resonance.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt).

## Sources

- [Hansen and Sharpe, introductory discussion](https://arxiv.org/pdf/1901.00483) and [Three-particle scattering amplitudes from lattice QCD](https://arxiv.org/abs/2601.04147) give the context.
- [Multi-particle NBS asymptotics](https://arxiv.org/pdf/1303.2210) and [energy-independent potentials above inelastic thresholds](https://arxiv.org/pdf/1212.4896) develop the earlier framework with nonrelativistic restrictions in the multiparticle case.
- [HAL QCD at nonzero total momentum](https://arxiv.org/pdf/2112.00929) and [interaction potentials for moving pairs](https://arxiv.org/pdf/2301.06038) treat the moving-frame issue.
- [Lattice Haag–Ruelle scattering theory](https://arxiv.org/pdf/1412.2970) supplies the packet theorem and almost-local operators. [Patella and Tantalo](https://arxiv.org/pdf/2407.02069) and [Scattering asymptotic conditions in Euclidean relativistic quantum theory](https://arxiv.org/pdf/1512.03651) give related direct Euclidean scattering methods.

Text and data CC BY 4.0. Code Apache-2.0.
