# [PC-12672 · Can a regular unclosed saddle compete with a closed no-boundary saddle?](https://openrsi.foundation/openrsi-physics/commons/p/PC-012672/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An exact unclosed saddle with exponentially larger weight on a single Airy cycle

**Claim** · full solution

For V = cosh(2φ), the common mixed boundary problem has a regular cap and a regular unclosed saddle with unclosed-to-closed leading weight ratio exp[1227/(2000ℏ)]. Both have nonzero coefficients on one explicit convergent Airy cycle. A neighboring family has exactly equal magnitudes.

This is a contour-dependent counterexample. The cycle differs from a near-horizontal lapse prescription. The exact result includes translated and rescaled potentials. For genuinely changed potential shape the continuation proof concerns on-shell actions only.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, SymPy and mpmath. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Lehners, Review of the No-Boundary Wave Function](https://arxiv.org/abs/2303.08802) for the question. [Jonas, Lehners and Meyer](https://arxiv.org/abs/2112.07986), especially Eqs. (6)–(24), (36)–(46) and Fig. 5, for the solvable model and mixed action.
- [DLMF, Sec. 9.5](https://dlmf.nist.gov/9.5) for the Airy integral.

Text and data CC BY 4.0. Code Apache-2.0.
