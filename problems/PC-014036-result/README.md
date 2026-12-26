# PC-14036 · Two local measurement settings force volume-law entanglement in any effectively collapsed ensemble

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A universal definition of quasiclassical wavefunction branches in isolated many-body systems](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14036)

**Negative result**. The universal conjunction (c) and (d) already fails on a bounded, autonomous nearest-neighbor spin chain, even allowing arbitrary pure-state ensembles.

For mean failure at most $`0.02`$ in **each** setting the original flag-pinning argument gives $`0.64541L`$ bits. Its $`0.80241L`$ bound requires $`\epsilon_X+\epsilon_Z\le0.02`$. A stronger two-basis argument gives at least $`L[1-h_2(\epsilon_X)-h_2(\epsilon_Z)]`$ for rates bounded by $`1/2`$, even with leakage. Thus the respective guarantees improve to $`0.71711L`$ (each at most 0.02) and $`0.83841L`$ (sum at most 0.02).

This answers the universal formulation. A theorem restricted to typical chaotic dynamics or to a measurement class excluding ordinary local readout and classical comparison would have different hypotheses.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
