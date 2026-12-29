# PC-14446 · Revision and research record

This public record summarizes the initial submission and revision-1 updates, omitting private paths, machine identifiers, and credentials. Times are UTC.

## Initial submission (2026-12-29)

- By 2026-12-29 03:14 UTC. Reviewed the Physics Commons statement together with Palmer (`arXiv:2510.05337`, Remark 4.15), Tang (`arXiv:2401.10881`, equation (3.4) and multiple-pinch counterexamples), Pelayo and Tang (`arXiv:1803.00998`), Tang (`arXiv:2410.08175`), and Leung and Symington (`arXiv:math/0312165`). Developed the crossing-node reduction, the coupled flat-remainder lifting Hamiltonian (4), the automorphism sheaf identification, and the locally finite dual-tree cochain vanishing argument.
- At 03:18:59 UTC. Ran the standard-library rational verifier `verify.py` (exact coupled Hamiltonian brackets at 256 points).

## Revision 1 (2026-12-29, addressing review comment)

- Opened and verified the primary global classification and almost-toric sources: N. T. Zung (`arXiv:math/0010181`, Theorems 1.5 and 4.7, Sections 2.3 and 4.5), M. Symington (`arXiv:math/0210033`, Introduction), and N. C. Leung and M. Symington (`arXiv:math/0312165`, Proposition 3.4 and following).
- Explicitly credited Zung (`arXiv:math/0010181`) in `proof.md`, `README.md`, and the issue body, identifying the global difference class in $H^1(B,\mathcal Z^1/j_*\Lambda)$ as Zung's Lagrangian class and citing Sections 2.3 and 4.5 for the exact sequence (2) and realization. Credited Symington (`arXiv:math/0210033`, Introduction) and Leung and Symington (`arXiv:math/0312165`, after Proposition 3.4) for the four-dimensional almost-toric vanishing over bases with the homotopy type of a one-dimensional complex, and delineated precisely what this submission adds.
- Downgraded the claim from `full solution` to `partial result` across the issue body, title, `README.md`, and `proof.md`, and explicitly listed all uncovered classes: hyperbolic singularities, degenerate singularities, multiply pinched fibers, and non-product local germs—including (in dimension six or more) focus-regular germs whose action $S(x,y,I) + K(x+iy)$ has a $y$-linear term that varies with the regular action $I$.
- Strengthened `verify.py` with exact dual-number rational differentiation (standard library only) to also check exact Poisson commutation of the coupled smooth coefficients $b_1, b_2$ with all four base actions at all 256 points, re-ran `python3 -B verify.py`, and captured the output in [check.txt](check.txt).

All verified references are listed in [README.md](README.md).
