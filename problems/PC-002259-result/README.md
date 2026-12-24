# PC-2259 · An attainable transverse charge frontier with an exact-conservation swap battery

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Efficiency versus extractable charge-work tradeoff in quantum engines with noncommuting conserved charges](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2259)

**Full solution**. A specified non-Abelian finite-cell engine. Bound the efficiency at required stored transverse polarization and match its first finite-bath correction with one fixed family of finite batteries.

The entropy envelope is attained exactly at every battery grid point. At any prescribed minimum transverse work in a bounded range the optimal efficiency is within $`O(M^{-2})`$ of that envelope. The spin penalty contains $`\operatorname{atanh}(r)/r`$ instead of the inverse ordinary transverse variance alone.

The battery family is deliberately large and prepared, can supply a reference frame, and is consumed. Only its total entropy must return. This is a sharp asymptotic frontier for the specified design, not a claim of optimality for small reusable or initially charge-invariant storage.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
