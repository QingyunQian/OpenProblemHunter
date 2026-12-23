# PC-90516 · Interchange spectra at the one-third gap threshold and a multiplicity sieve at lower gaps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the interchange spectrum determine the number of triangles?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90516)

**Partial result**. Full-spectrum recovery for arbitrary-order graphs above a lower connectivity threshold, with a general congruence below it.

For all sufficiently large $`n`$ of any arithmetic type, ordinary gap $`\lambda_2\ge n/3+2`$ forces every interchange-cospectral competitor to have the same Laplacian spectrum and triangle count. More generally for fixed $`r\ge2`$ and $`\lambda_2\ge n/(r+1)+r`$, we recover each positive Laplacian multiplicity modulo $`n/\gcd(n,\mathrm{lcm}(1,\ldots,r))`$. Explicit finite-size tests are given.

The general inverse problem remains open. The result is exact in the stated regime, including when the competitor was not assumed dense or regular.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
