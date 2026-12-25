# PC-14036 · Two local measurement settings force volume-law entanglement in any effectively collapsed ensemble

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A universal definition of quasiclassical wavefunction branches in isolated many-body systems](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14036)

**Negative result**. The universal conjunction (c) and (d) already fails on a bounded, autonomous nearest-neighbor spin chain, even allowing arbitrary pure-state ensembles.

Two settings of simultaneous on-site measurements suffice. At mean disagreement probability at most $`0.02`$ in each setting, the branch-average entropy across one cut must exceed $`0.802L`$ bits on $`L`$ cells. This rules out even subvolume average entanglement. The bound tolerates leakage from the encoding in individual branches.

This answers the universal formulation. A theorem restricted to typical chaotic dynamics or to a measurement class excluding ordinary local readout and classical comparison would have different hypotheses.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
