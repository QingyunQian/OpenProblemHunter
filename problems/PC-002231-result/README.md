# PC-2231 · Three conserved expectations reconstruct both split-gas correlations in a two-rapidity benchmark

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Few-parameter statistical ensemble for stationary states of small isolated quantum systems with nonlocal symmetries](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2231)

**Partial result**. Exact two-particle ($`N=2`$) reconstruction of both split-gas correlation functions for one interaction strength and preparations within two chosen relative modes, plus a larger-$`N`$ symmetry argument taking the exact stationary state of a fixed seed as an offline input.

For $N=2$ in the two-mode family, two population measurements and one nonlocal exchange observable give zero analytical error on both $`G(x)`$ and $`I(x)=\tfrac18[\sum_m w_m e^{-2i\pi m x}+(1-w_0)]`$. The momentum populations supply the harmonics while inversion coherences supply the strictly positive constant $`(1-w_0)/8`$; keeping $`(1-w_0)/8`$ exact yields a $`2/(3M^3)`$ uniform truncation bound on $`I(x)`$. For $`N>2`$, deriving the stationary state from a few conserved expectations or evaluating correlations across general particle numbers and preparations remains open.

This is a preparation-dependent benchmark, not a universal few-charge Gibbs ansatz. The larger-N extension requires a fixed seed response calibrated once per particle number. Two-body formulas need no fitted stationary data.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
