# [PC-11486 · Thermodynamic uncertainty relations for currents recorded by milestoning](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11486)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Sharp milestone precision with memory and long-time bounds for inertial currents

**Full solution.** I derive a finite-window entropy bound including parity reversal, a stronger family of long-time bounds at arbitrary separated milestones using the observed second interval moment, and σ ≥ 2j²/v under a placement test for even dynamics. The last bound is optimal at each nonzero j and positive v in that class even with unbounded memory and direction-dependent times. Without the test a single pair in a 40-state bidirected network gives 2j²/(vσ) > 1.0296. For inertia I prove a long-time bound using centered force variation and a sharp record-only bound for longitudinal winding in a translation-invariant class, including a nonconstant-force example.

The single-pair counterexample and general clock improvement are in counterexample.md. For inertia the finite-window bound (1) includes the parity cost B and tends to zero at positive variance rate. The previous uncentered expression in (4) was vacuous and is withdrawn. The revised Section 5 proves a different bound exceeding 3.44 for a driven shear and gives constant-force saturation of the record-only inequality. All long-time results require the dynamics and placement assumptions stated with them.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Posing perspective https://arxiv.org/abs/2412.02675 and review https://arxiv.org/abs/2512.07772

Semi-Markov and milestone results https://arxiv.org/abs/2111.13113 and https://arxiv.org/abs/2606.17033

Microscopic and exchange relations https://arxiv.org/abs/1512.02212 and https://arxiv.org/abs/1904.07574

Inertial uncertainty relation https://arxiv.org/abs/1901.05715 and caveat https://arxiv.org/abs/2110.02213

Underdamped local-velocity bounds https://arxiv.org/abs/2202.10696

Text and data CC BY 4.0. Code Apache-2.0.
