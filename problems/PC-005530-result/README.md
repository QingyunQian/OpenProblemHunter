# PC-5530 · A pump-written Chern interface with a common-shift tolerance and finite flight bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Pump-controlled Chern interfaces from multiwave mixing or phonon–polariton interactions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5530)

**Partial result**. A lossless photonic coupled-mode construction with engineered differential shifts and a conditional small common-mode error bound.

At zero common shift the interface has unit velocity at the crossing, with an explicit finite-strip error. A common shift c retains the shared internal gap at the original probe for absolute c below one in this example. The same-sign Kerr case is outside this regime.

The finite-time steering estimate with common shift has an extra error linear in time times the shift. Opposite shifts require material or resonant engineering. A single generic Kerr medium is not assumed to realize them.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
