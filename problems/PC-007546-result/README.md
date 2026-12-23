# PC-7546 · Exact scaled pressure for labeled two-orders and Fisher zeros obstructing continuation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Continuum-like behavior in the oscillatory two-order causal-set sum](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7546)

**Partial result**. The controlled-continuation part of the question. I determine the real scaled pressure and an interval observable, and prove a shrinking analyticity radius at the origin. The normalized limit at the fixed imaginary point remains open.

For $`0<\epsilon\le1`$ and $`\beta=z\log N/N`$ the log partition function divided by $`N\log N`$ tends on the real line to $`\max(2,1+2\epsilon^2\max_j z f_j)`$. Zeros in the rescaled plane accumulate at both real corners. For $`0<\epsilon<1`$ above the positive corner the link density tends to $`1/4`$ per $`N^2`$.

The real scaling and the pole obstruction do not justify a substitution of an imaginary argument into the limiting pressure. They do rule out a single high-temperature Taylor expansion reaching the requested point.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
