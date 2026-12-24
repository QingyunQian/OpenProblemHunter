# [PC-5650 · Experimental witnesses of bottleneck dimension for single-system photonic devices](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5650)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Semidefinite outer tests and calibrated witnesses for noisy instrument compression

**Full solution.** Finite-dimensional instrument families outside the d-simulable set are separated by a convergent hierarchy of semidefinite outer tests. For a two-setting noisy qubit instrument the exact menu error is 1.8, numerically reproduced for 6 and 14 reference supports. The 14-support outer SDP excludes one-level simulation, and a separate six-state qutrit test excludes two levels with explicit errors.

The demonstration is theoretical, using specified noisy photonic instruments. No experimental counts are claimed. The qubit data include both outer SDPs, their net guarantees and analytic certificates.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy, CVXPY and SCS. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Instrument definition https://arxiv.org/abs/2604.06528

Prior subspace simulation methods for measurements https://arxiv.org/abs/2202.12980

Photonic encodings https://arxiv.org/abs/2608.25010

Text and data CC BY 4.0. Code Apache-2.0.
