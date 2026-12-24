# PC-14342 · Strict ordering of every finite-spin Wigner spectrum with an asymptotically sharp ratio bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Finite-spin sign and magnitude ordering of the spherical Wigner kernel](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14342)

**Full solution**. Both signs and adjacent magnitudes for all integer and half-integer spins in the all-positive multipole convention. This proves the two assertions in Eq. (12) of Denis, Davis, Mann and Martin.

Put $`N=2j`$ and $`a_k=(-1)^k\Delta_{j,j-k}`$. For every $`N\ge1`$, all $`a_k>0`$ and $`a_{k+1}/a_k<(2N+1)/(2N+3)`$ for $`0\le k<N`$. For fixed $`k`$, $`a_k=2-(2k+1)/N+o(N^{-1})`$. The proof converts the Clebsch–Gordan sum into a binomial sum of positive weights and proves a contraction of consecutive weights by odd central differences.

The proof is analytic. A separate exact Racah-sum calculation checks 30,244 rational coefficients and uses integer square-root enclosures to certify 812 signed eigenvalues and 776 adjacent ratios. The large-spin expansion is only for fixed k. The finite-spin inequalities are uniform in k. No claim is made for other multipole signs or for the outer-ball conjecture of the same paper.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
