# PC-3401 · A same-record contraction test and a scalar stabilizer with noncommuting excited-sector dynamics

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Control-oriented reduced-order quantum filtering criteria beyond quantum non-demolition measurements](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3401)

**Full solution**. Sufficient conditions for preserving a full-state exponential stabilization guarantee under exact or approximate reduction. The model example has a genuinely nonclosed projection and a non-QND measured observable.

A two-variable generator inequality trades observer error against contraction. In the example the controller needs just one scalar. An explicit robustness margin accounts for the innovation mismatch, and the target is invariant for consistent initialization.

These are sufficient conditions for a contraction-based law. No general necessity claim or recurrence hypothesis is needed. In the example physical relaxation already assists stabilization.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
