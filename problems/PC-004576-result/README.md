# PC-4576 · Signed occupation diagrams for interacting Floquet kicks in all seven additional symmetry classes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Many-body diagrammatic spectral form factor across the ten-fold Altland-Zirnbauer symmetry classes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4576)

**Full solution**. Exact finite-time random-phase construction in AIII, BDI, CII, D, C, DIII and CI. The phase ensemble is explicitly specified in each class.

Replace equal visit multisets by equality of signed orbit counts. A Fourier recursion sums the weighted diagrams, including repeats and the disconnected part. Opposite visits can cancel within a single trace. Ordinary two-trace permutation pairing already misses terms at time two. In addition, for an explicit interacting class D kick on $`2m`$ states the connected form factor is $`t+o(1)`$ and the raw form factor is $`t+\mathbf1_{2\mid t}+o(1)`$, uniformly when $`t\log(t+1)=o(\log m)`$. This agrees with the even special-orthogonal ensemble. The kick is fixed, with randomness only in the repeated configuration phases.

The finite formulas are exact for the specified quenched ensembles. The asymptotic statement concerns the explicit D family only. It does not presume a universal large-system ramp, spatially local random phases, or independent quasienergies. The symmetry operators act on the many-body Hilbert space.

For this same D family I further obtain a joint central limit theorem for distinct positive times $`t_i=o(m^{1/48})`$, with fixed vector dimension. The centered traces scaled by $`\sqrt{t_i}`$ have independent standard Gaussian limits. The connected ramp has absolute error $`o(1)`$ for $`t=o(m^{1/52})`$. The proof uses phase cumulants to remove collisions exactly and the rank of a binary transition matrix to count exceptional visits. This is polynomial in the Hilbert-space dimension. It does not assert universality for short-range kicks.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
