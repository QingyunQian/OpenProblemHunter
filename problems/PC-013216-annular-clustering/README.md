# PC-13216 · An analytic low-temperature neighborhood without annular clustering

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13216) · [Full proof](proof.md) · [Work log](log.md) · [Selected redacted execution records](trace/commands.jsonl)

The proposed implication fails for the allowed discrete-symmetry interaction family. Two ordered squares are joined by two bonds. A central bond remains correlated with the product of two far corner spins. The latter is in the exterior algebra, as a product of allowed bonds along the outer rim.

The proof uses a fixed inhomogeneous coupling pattern on a complete square grid. All symmetry-preserving one-site and nearest-neighbor Pauli coefficients can vary independently throughout a common complex polydisc, including on the sites that are free at the base point. Section 3 proves the uniform extensive logarithm bound by an exact gas expansion. Section 4 handles positive norm-one postselections of any prescribed bounded size. No analyticity path from infinite temperature is assumed.

## Optional checks

Run `python3 -O check.py` with Python 3.9 or later and no dependencies. See [output](check_output.txt). The task uses expert review. There is no official checking program.

1. For squares of side two and three, the script compares the partition and three moment polynomials coefficient by coefficient against the bridge factorization, leaving the two edge weights symbolic. The free spins cancel in the common normalization. These small instances test the algebraic identity, independently of the asymptotic choice of annulus.
2. It checks the active metric for four sizes and enumerates every basis configuration of a 4-by-4 sample for two ordered words of Pauli events. A spectator participates. Recording the defect counts separately on each time slice keeps the diagonal weights symbolic. Switching the order of an anticommuting pair reverses the coefficients.
3. The program does not establish uniform analyticity. That part is a proof for arbitrary volume, multiplicity and insertion times.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
