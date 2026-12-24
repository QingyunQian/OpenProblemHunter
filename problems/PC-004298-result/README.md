# PC-4298 · An interrupted-sweep width with separate departure and settling certificates

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Operational Landau–Zener jump-time measurements across coupling regimes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4298)

**Full solution**. Quantify a reproducible finite-window width for both projectors, including recrossings, temporal uncertainty and loss of identifiability.

On the specified stop grid at squared coupling 4, the nominal diabatic and energy widths are 5.469 and 11.145 in sweep units. A population uncertainty of 0.00005 broadens the second estimate to roughly 9.45 through 14.67. At 8 and 16 the energy contrast fails the stated resolution test.

The table is a predicted interrupted-sweep experiment with numerical refinement tests. No experimental data are claimed. Window, threshold and timing resolution are part of the observable. Small changes in those choices can change which oscillation determines the reported width.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
