# PC-90663 · A rigorous exponential Curie window for the lattice Kondo impurity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The Kondo problem: prove complete screening of a magnetic impurity and the Wilson ratio 2](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90663)

**Partial result**. A one-sided constraint on the screening crossover for the hopping band in the question. It uses the thermodynamic impurity susceptibility with a uniform field and the electron background subtracted.

For every $`0<c<2/3`$, uniformly for $`1\le\beta\le\exp(c/j)`$, $`\chi_{\rm imp}(\beta;J)/\beta=1/4+O_c(J)`$ as $`J\downarrow0`$. Screening to any fixed fraction of the free Curie coefficient must wait at least this long in inverse temperature. This does not take $`\beta`$ to infinity at fixed $`J`$.

The constant 2/3 is a sufficient exponent from an absolute-value estimate. No monotonicity, zero-temperature susceptibility, Wilson number or Wilson ratio is inferred.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
