# [PC-15674 · Are the semiclassical anomalies of Diósi's stochastic Schrödinger–Newton equation completely masked by its spontaneous collapse?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15674)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A finite-time interferometric witness of attraction between alternatives under the full SSNE

**Full solution.** Collapse does not mask every anomaly. In Eq. (16), two proper preparations with identical initial density operators differ by more than 0.003 in a bounded interference observable at $`t=0.8/\kappa`$, $`\kappa=6GM^2/(5R\hbar)`$. This uses a finite-width, three-path rigid sphere. The signal comes from the potential difference of a spatially disjoint alternative. The estimate includes the collapse noise, the kinetic term and all intrawell modes.

The bound is analytic for finite widths and finite times. The program certifies one example by rational arithmetic. This addresses branch attraction in principle, without a remote steering assumption or a claim of current experimental feasibility.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

L. Diósi, Schrödinger–Newton Equation with Spontaneous Wave Function Collapse, https://arxiv.org/abs/2210.15057, especially Eqs. (1), (2), (7)–(10) and (16). I use the normalized trajectory equation, averaging after evolution.

The example in SI units uses rounded CODATA values, https://physics.nist.gov/constants/.

Text and data CC BY 4.0. Code Apache-2.0.
