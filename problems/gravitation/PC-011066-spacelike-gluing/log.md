# PC-11066 · AI-assisted research record

This public record summarizes the initial submission milestones and revision-1 updates, with UTC checkpoint times. It omits private paths, machine identifiers, unrelated tasks, and credentials.

## Initial submission (2026-12-29)

- 2026-12-29 03:14:18 UTC. Checked the cited HHPS, gravitational splitting, and null dressing sources and searched for spacelike edge-mode reductions. Used a smooth collar and a common orientation to formulate gauge and radiative matching.
- By 2026-12-29 03:15:21 UTC. Formulated a finite-jet count using only gravitational rows. The remote CPU verifier (Python/SymPy) returned 2740 against 2730 at order 12, checked triangular interpolation, and obtained bracket rank four in the flat symbol test.
- 2026-12-29 03:18:51 UTC. Compared against the local compatibility-operator and algebraic quantization literature. The general argument uses the dimension inequality to produce a nonisotropic pair of symbols. The flat example alone would not demonstrate the result for a collapse background.

## Revision 1 (2026-12-29)

- 2026-12-29 20:45–20:49 UTC. Addressed both review points from revision-1 feedback:
  1. Relabeled the submission cleanly as a **partial result** in `proof.md`, `README.md`, and the updated issue draft, stating plainly what is proved (all-order smooth presymplectic matching across $S$, Weyl-algebra subquotient and auxiliary covariance completion of $V = D/\operatorname{rad}(\omega_D)$, local finite-jet existence of compactly supported interior pure-graviton canonical pairs, and leading semiclassical affine shift) and what remains open (separate radiative and edge-mode/charge gluing conditions, separate interior and exterior Hilbert spaces, the Hilbert-space structure replacing $\mathcal{H}_{\text{ext}} \otimes \mathcal{H}_{\text{BH}}$, exact characterization of exterior-fixed interior data, and nonlinear subregion independence / the HHPS soft-hair argument).
  2. Opened and verified Delay (`arXiv:1003.0535`), Beig and Chruściel (`arXiv:1701.00486`), Folkestad (`arXiv:2311.09403`), and Hintz (`arXiv:2306.07715`), plus all previously cited sources, and added a dedicated comparison subsection in Section 4 of `proof.md` and in `README.md` clarifying what the finite-jet existence argument adds (and does not add) beyond them.
  3. Extended `verify.py` with checks for the homogeneous isotropic sum (`2730`) and canonical symplectic sign identities ($J^T = -J$, $J^2 = -I$, $J^T J = I$, $J^T J^2 = J$), re-ran it remotely with Python 3 and SymPy (without `-O`), and saved stdout to [check.txt](check.txt) (all assertions passed).

The problem and prior work are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.
