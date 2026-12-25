# PC-7345 · All-order gate variance localization in the ballistic meeting window

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Localization of gate contributions to higher-order OTOC fluctuations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7345)

**Partial result**. Single gates and arbitrary interaction sets, with an asymptotically sufficient interval in every layer at the ballistic meeting depth and for sublinear overshoot.

For every fixed moment order, the total variance from all sets touching the exterior of an explicit strip is superpolynomially small. At depth $`d=5(n-1)/3+o(n)`$ its width is $`O(\sqrt n\log n+|d-5(n-1)/3|)`$. Conditional on inverse-polynomial variance, this retains a fraction tending to one. An exact tensor contraction gives each individual contribution at any depth.

This is a partial result. The strip proves sufficiency in the meeting window. It does not prove that every depth with inverse-polynomial variance lies in that window, nor that many singletons carry a specified lower bound. The contraction can be expensive.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
