# PC-4563 · Generic controlled dual unitaries are singular in every size q ≥ r ≥ 3

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Real dimension of the set of dual-unitary brickwork gates with local dimensions q and r](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4563)

**Partial result**. Local dimension and smoothness at generic controlled points, with a dimension loss growing at least as the three-halves power of the smaller local dimension.

At generic controls with $`q\ge r\ge3`$, the local dimension is at most $`qr(q+r-1)-4\lfloor r/3\rfloor`$. A second bound subtracts $`\Omega(r^{3/2})`$. At $`q=r=3`$ the generic controlled local dimension is exactly 41. The span of velocities of actual curves still has the full linearized dimension.

I do not give the global maximum in general dimensions. The 41-dimensional local result refers to generic controlled points and is compatible with other families of larger dimension.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
