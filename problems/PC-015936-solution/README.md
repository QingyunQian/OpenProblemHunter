# [PC-15936 · Minimal-photon efficient linear-optical entangled-state analyzer for odd qudit dimensions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15936)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A five-bin block gives minimal-photon odd-dimensional analyzers with success 2/d² for d ≥ 5

**Full solution.** For every odd d ≥ 5 I give a passive three-port time-bin analyzer using exactly d−2 auxiliary photons, with entanglement-swapping success 2/d². The two-hole amplitudes form a symmetric unitary with zero diagonal, obtained from a five-cycle and disjoint pairs. A one-auxiliary-photon qutrit variant with a vacuum filter succeeds with probability 1/81 including the filtering cost.

This is a conclusive maximally entangled projection with outcome-dependent correction. It does not claim unambiguous discrimination of a preassigned full Bell basis. As in the benchmark the auxiliary entangled state is a resource and its source efficiency is separate.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Bharos, Markovich and Borregaard, efficient even-dimensional analyzer https://arxiv.org/abs/2401.15066

Odd-dimensional embedding and comparison https://arxiv.org/abs/2505.16816

Text and data CC BY 4.0. Code Apache-2.0.
