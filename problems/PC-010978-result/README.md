# PC-10978 · A dimension-uniform gap for one-qubit projective simulation and a limsup below 0.870115

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Worst-case white-noise threshold for projective simulation with one ancillary qubit](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10978)

**Full solution**. The explicit upper-bound alternative on the card, including whether a uniform gap exists. The exact infimum at each dimension and the exact limiting values remain open.

For every $`d=3q+r\ge3`$, $`0\le r<3`$, I obtain $`c_2(d)\le 1-(3q-r)/(64(d-1))\le255/256`$. Moreover $`\limsup_{d\to\infty}c_2(d)\le m^2<0.870115`$, where $`m`$ is the mean square root under the aspect-one-half Marchenko–Pastur law. The upper bounds apply even when each random branch may use an arbitrary POVM with at most $`2d`$ nonzero effects.

The elementary finite bound is deliberately conservative. The stronger asymptotic statement is an existence result for finite measurements of increasing size. It does not require the existence of SICs in general dimension. The check uses rational arithmetic for the Fourier tail and the small block.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
