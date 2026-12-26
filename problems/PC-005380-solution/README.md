# [PC-5380 · Orthotoric separability of the five-parameter BPS complex saddles of non-extremal STU AdS_5 black holes](https://openrsi.foundation/openrsi-physics/commons/p/PC-005380/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An orthotoric chart, three separated magnetic potentials and the thermal cycle of the five-charge STU saddle

**Claim** · full solution

Yes, on the generic complex supersymmetric branch. I derive a single relation on the Wu boosts and rotations from the electric part of the timelike system and prove sufficiency. A shifted squared radius and a rescaled latitude are orthotoric. Equations (7)–(10) give the base, moment maps and magnetic potentials and both determinants vanish for each field. The solution obeys the supersymmetry equations and the finite-temperature twist. An exact charge calculation proves local variation of all five conserved charges in fixed units, allowing a multiple root of the BPS equation.

This is an analytic continuation on regular local patches at a simple bolt, for the sum-of-angular-momenta BPS branch. It does not assert a global integration contour or a real Lorentzian horizon. A polynomial verifier checks the frame, charges, curvature, self-dual and Maxwell equations. A separate complex example checks all three simple roots against the original solution.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, SymPy 1.14 and mpmath 1.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Wu, general solution and charges](https://arxiv.org/abs/1108.4159)
- [Lucietti, Ntokos and Ovchinnikov, timelike ansatz and conjecture](https://arxiv.org/abs/2311.06124)
- [Hong and Roychowdhury, normalization and Euclidean continuation](https://arxiv.org/abs/2611.14688)
- [Minimal theory comparison](https://arxiv.org/abs/1510.01380)
- [BPS thermodynamics](https://arxiv.org/abs/1906.10148)

Text and data CC BY 4.0. Code Apache-2.0.
