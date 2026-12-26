# [PC-8742 · Center of mass from limiting STCMC surfaces at null infinity](https://openrsi.foundation/openrsi-physics/commons/p/PC-008742/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The fourth-order dipole determines the STCMC center at null infinity

**Claim** · full solution

An exact family of asymptotically Schwarzschildean cones realizes any bounded slowly varying center, including sin(log σ) along one axis. Convergence is equivalent to convergence of the background fourth-order mean-curvature dipole. On a compatible smooth vacuum Bondi cut the result agrees with both cited boost charges divided by the energy, and translated Schwarzschild gives the usual additive law.

The counterexample uses the absence of a field equation in the stated decay hypotheses. The comparison specifies the common domain of the center prescriptions and distinguishes a translation from changing the affine radius on a fixed cone. A nontrivial boost out of the rest frame does not preserve the assumptions.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later with SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Foliations of asymptotically Schwarzschildean lightcones, Definitions 2.5–2.10, Proposition 3.3, Theorem 5.2 and Section 6](https://arxiv.org/pdf/2412.17563) give the asymptotics, centered estimates and question.
- [On uniqueness of constant spacetime mean curvature surfaces](https://arxiv.org/pdf/2607.11411) treats a larger uniqueness class.
- [Chen–Keller–Wang–Wang–Yau, Sections 1–2](https://arxiv.org/pdf/2102.03221) and [Chen–Wang–Wang–Yau, Eq. (1.8)](https://arxiv.org/pdf/2107.05316) specify the charge conventions.
- [Keller–Wang–Yau, Propositions 2 and 5](https://arxiv.org/pdf/1811.02383) and [Chen–Wang–Wang–Yau, BMS transformations](https://arxiv.org/pdf/2305.04617) give related metric and transformation formulas.

Text and data CC BY 4.0. Code Apache-2.0.
