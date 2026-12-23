# PC-90402 · An all-adjacent-pairs rainflow bound K < 11.34 using amplitude thresholds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[How much can the single-moment method overpredict Gaussian rainflow damage per log bandwidth?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90402)

**Improvement of the published record**. Constructive upper side of the requested enclosure. The lower side and the factor 1.10 target remain open.

The comb of radix 900 gives $`K<11.34`$, improving $`11.4062`$. A different neighboring pair is clipped at each variation threshold. This allows every adjacent interaction to contribute without double counting and needs no interval quadrature.

The test program proves the strict numerical inequalities with standard-library rational arithmetic. It does not evaluate a sample history or assume optimality of a comb.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
