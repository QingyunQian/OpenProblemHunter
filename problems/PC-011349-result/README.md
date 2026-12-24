# PC-11349 · A terminating all-prime formula for the least uniform entropy-equality scale

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Minimum guaranteed partition size for spurious-free Levin–Wen entropy](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11349)

**Partial result**. Determine the minimal uniform threshold algorithmically for the numerical requirement that the concave entropy combination equals its intrinsic value at every subsequent size. Give a practical finite-region rank test and an explicit growing obstruction.

The formula has no unbounded prime search. Each possible last failure reduces to finitely many rational ideal tests and explicit searches over the prime divisors of nonzero integer certificates. In addition $`L_*(1,q)=1`$ and $`L_*(r,q)\ge r-1`$ for $`q\ge2`$.

This is an algorithmic result, not a simplified growth law. I mark it partial since equality of the entropy number at a very small window does not itself classify individual boundary operators if the window cannot support every charge type. The symbolic worst-case algorithm can be extremely expensive.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
