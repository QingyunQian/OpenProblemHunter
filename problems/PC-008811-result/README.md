# PC-8811 · Multiscale qutrit exclusion forces vanishing ontic-overlap ratios at every anchor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Arbitrarily small ontic-overlap ratios for qutrit preparations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8811)

**Full solution**. The arbitrary pure-state qutrit model with projective measurements, without assumptions on dynamics or preparation independence.

For every fixed pure qutrit anchor, a single model-independent sequence of finite layers forces the sum of the layer-average overlap ratios to be at most 34. Thus the infimum is zero even with one state fixed. The first $`L`$ layers force some ratio to be at most $`34/L`$.

The selected pairs can approach orthogonality. This gives neither disjoint supports for all distinct states nor a dimension-independent lower bound on the quantum overlaps of the selected pairs. The argument allows measurement contextuality.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
