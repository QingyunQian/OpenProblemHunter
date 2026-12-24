# PC-11460 · All sequential nondisturbance complexes with minimal nonfaces of size at most four

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[General compatibility patterns for state-independent sequential nondisturbance](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11460)

**Partial result**. A realization theorem with one common instrument assignment on faces and instrument-independent impossibility on every nonface, through rank four of the minimal obstructions.

A transient qubit feeds a classical register. Parity-conditioned word laws agree on the required shorter records, yet full NSIT would fix a nonzero effect confined to the qubit. Equality in a channel contraction forbids this. Direct sums combine arbitrarily many overlapping obstructions.

Partial for unrestricted complexes. The parity construction here stops at four. I do not infer impossibility for larger minimal nonfaces from that limitation.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
