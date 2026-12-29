# PC-6242 · Revision and research record

This public record summarizes the initial submission and revision-1 updates, omitting private paths, machine identifiers, and credentials. Times are UTC.

## Initial submission (2026-12-29)

- 2026-12-29 02:59:14 to 03:10:46 UTC. Read the official statement and background literature (Killing-vector construction, Weyl doubling, Brill–Lindquist initial data, and chiral Plebański variables). Derived equation (1) by separating the conformal Hessian into Coulomb pole terms and analyzed the three-centre Petrov type I example via the KID equations and vanishing Cotton tensor.
- Verified initial exact symbolic checks in `verify.py` using Python 3 with SymPy (`det E = -16/343`, positive cubic discriminant `105629184/40353607`, zero Euclidean centre stabilizer, chiral contraction, and one-centre coefficient).

## Revision 1 (2026-12-29, addressing review comment)

- Downgraded the claim across `README.md`, `proof.md`, and the issue body from `full solution` to `partial result`, placing all explicit limits directly next to the headline results:
  - Flat Maxwell copy covers only time-symmetric, conformally flat vacuum initial data; formula (1) covers only finite point-charge superpositions, requires the additive normalization of $\Phi$ as extra data beyond $F=dA$, and gives no gauge-theory description away from the initial slice.
  - Curved-space chiral Yang–Mills rewriting takes the gravitational solution's own spin connection and physical conformal geometry (plus volume form and branch choice) as input and requires an invertible chiral curvature block ($\det\Psi\neq 0$), excluding Petrov types N, III, O, and zero-eigenvalue type I loci.
- Opened and verified the primary sources behind Section 3: Cheung and Mangan (`arXiv:2108.02276`, Section 4.4.3) and Peldán's review of the Capovilla–Dell–Jacobson connection formalism (`arXiv:gr-qc/9305011`, Section 2.8, equations (2.196)–(2.197) and following). Added explicit credit in `proof.md` and `README.md` stating that no priority is claimed for either ingredient and clarifying the exact added packaging (bilinear form (2) with explicit volume/branch normalization, inverse compatibility tests, and nondegeneracy on the Section 2 example).
- Extended `verify.py` to additionally verify the Schwarzschild orthonormal eigenvalues `(-2, 1, 1)*m/R^3`, the symbolic $3\times 3$ traceless Cayley–Hamilton inversion identity `M * Psi = I`, and `det(Psi) = 0` exclusion on canonical Petrov N, III, and degenerate type I blocks; re-ran `python3 -B verify.py` and captured exact output in [check.txt](check.txt).

The problem and all verified prior sources are listed in [README.md](README.md).
