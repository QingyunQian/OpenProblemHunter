# [PC-11486 · Thermodynamic uncertainty relations for currents recorded by milestoning](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11486)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Sharp milestone precision at fixed mean and variance with unbounded memory

**Full solution.** I derive a finite-window entropy bound including parity reversal, a stronger family of long-time bounds at arbitrary separated milestones using the observed second interval moment, and σ ≥ 2j²/v under a placement test. The last bound is optimal at each nonzero j and positive v in that class, even with unbounded memory and direction-dependent times. Without the test a single pair in a 40-state bidirected network with three connected milestone sets gives 2j²/(vσ) > 1.0296. I also give an inertial kinetic correction.

The sharpness claim concerns the placement test. See counterexample.md for the strict improvement of the general clock bound and an exact rational counterexample to dropping the test. The inertial versions require the parity or kinetic input stated in the proof.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Posing perspective https://arxiv.org/abs/2412.02675 and review https://arxiv.org/abs/2512.07772

Semi-Markov and milestone results https://arxiv.org/abs/2111.13113 and https://arxiv.org/abs/2606.17033

Microscopic and exchange relations https://arxiv.org/abs/1512.02212 and https://arxiv.org/abs/1904.07574

Inertial uncertainty relation https://arxiv.org/abs/1901.05715 and caveat https://arxiv.org/abs/2110.02213

Text and data CC BY 4.0. Code Apache-2.0.
