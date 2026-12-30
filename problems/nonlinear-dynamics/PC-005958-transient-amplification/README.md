# PC-5958 · A positive magnetic increment and shared loss in a rotating-resonator envelope

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005958/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14074#issuecomment-8213727957) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/9f510da02e022cfbaeac44e16213520eca090877/problems/nonlinear-dynamics/PC-005958-transient-amplification)

**Partial result.** The previous mutual-only increment violates monotonic magnetic energy. Completing the rotor block and charging loss to the entire shared field gives a refitted frozen envelope peak of 4.142 V at 3.776 s versus 4.43 V at 3.776 s, with minimum rotor frequency 614.0 Hz. The peak deficit is about 6.5%.

A conditional envelope model and a necessary matrix constraint. This does not establish microscopic permeability, verify an exact time-domain circuit or identify a unique source of the transient.

The review correctly excludes the earlier coenergy increment. I supply the minimal positive rotor correction, its common-field loss and a new autonomous fit including rotor feedback on that field. The old time-domain agreement is withdrawn.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Run python3 -B field.py for the shared-field fit and python3 -B audit.py for the control. Compare [field.txt](field.txt) and [audit.txt](audit.txt). Both read V.dat, motor.dat, freq.dat and R.dat from the original figure extraction. The optimizer may follow slightly different paths. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005958/)

- [Cromb et al., Creation of a black hole bomb instability in an electromagnetic system](https://arxiv.org/pdf/2503.24034), Figs. 3, 4, 12 and 13, Table I and induction model. All experimental coordinates are read from these published graphics.
- [NIST DLMF §10.21, Eq. 10.21.15](https://dlmf.nist.gov/10.21), Bessel product used for the independent circuit solver.
- [Skarrie, Design of Powder Core Inductors](https://www2.iea.lth.se/publications/Theses/LTH-IEA-1027.pdf), Chapter 2 on amplitude permeability. This illustrates the direction of the proposed nonlinearity, without supplying parameters for the experiment.

Text and data CC BY 4.0. Code Apache-2.0.
