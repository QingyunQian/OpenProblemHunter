# PC-5218 · A reflected Ehrenfest maximum gives the stationary sandpile Gumbel law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Gumbel scaling limit for the stationary particle count of the stochastic sandpile model on the complete graph](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5218)

**Full solution**. Independent uniform destinations including self-loops and the sink, with the count taken at stationary drive epochs.

Write $`d=\tfrac12\sqrt{n\log(n/(2\pi))}`$ and $`a=n/(4d)`$ for $`n>2\pi`$. Then $`(\Xi_n-n/2-d)/a`$ converges to standard Gumbel. The exact finite-size law is the supremum of a stationary Ehrenfest chain minus an independent unit-rate Poisson process in continuous time.

The proof controls the random sink clock and excursion times on a growing interval. The exact rational tests compare the original driven chain and the proposed supremum law, including both parities. They cannot by themselves resolve the centering constant.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

[Original session extracts and separate revision tests](trace/record.md). The additional derivation is dated in [proof.md](proof.md#additional-derivation-25-december-2026).
