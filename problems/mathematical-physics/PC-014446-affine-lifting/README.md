# PC-14446 · Partial result: Lifting stratified affine isomorphisms for local products of regular, elliptic, and simple focus fibers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014446/) · **Partial result** · [Proof](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Revision record](log.md)

## Headline result (partial) and what is not covered

This submission is a **partial result** for PC-14446. For proper singular Lagrangian fibrations over a smooth stratified manifold with corners $B$ whose saturated local germs are **local symplectic products** of regular action-angle factors, standard elliptic factors, and four-dimensional **singly pinched** focus-focus factors:

- Every prescribed smooth stratified integral-affine isomorphism $h$ (even if $h$ couples distinct factors across intersecting nodal strata) **lifts locally** on saturated neighborhoods (Sections 1–2 of [proof.md](proof.md)).
- Identifying the automorphism sheaf over the identity as $\mathcal G = \mathcal Z^1/j_*\Lambda$ (Section 3) plugs into N. T. Zung's global classification framework, so the sole global obstruction is **Zung's Lagrangian class** in $H^1(B,\mathcal Z^1/j_*\Lambda)$, sitting in the exact sequence (2).
- In dimension four, a direct unrestricted-support dual-tree cochain proof (Section 4) shows this obstruction vanishes for every noncompact surface base or surface base with nonempty boundary, with no finite-type assumption or bound on the locally finite set of distinct simple nodes.

**What is not covered:**
- **Hyperbolic singularities** (any Williamson type containing hyperbolic blocks).
- **Degenerate (non-Williamson / non-Morse–Bott) singularities**.
- **Multiply pinched focus-focus fibers** ($k \ge 2$ critical points on one singular fiber), which have independent local symplectic invariants.
- **Germs that are not local symplectic products**, including (in dimension six or more) **focus-regular germs** whose local action $S(x,y,I) + K(x+iy)$ has a **$y$-linear term that varies with the regular action $I$**.

## Prior work credited and what is new

- **Global step (prior work):** The global difference class in $H^1(B,\mathcal Z^1/j_*\Lambda)$ is **N. T. Zung's Lagrangian class** ([arXiv:math/0010181](https://arxiv.org/abs/math/0010181), *Symplectic Topology of Integrable Hamiltonian Systems, II: Topological Classification*): Zung's Theorems 1.5 and 4.7 classify roughly symplectically equivalent systems up to global fiberwise symplectomorphism by this class, and Sections 2.3 and 4.5 already establish the exact sequence (2) and the realization of every cohomology class.
- **Four-dimensional vanishing over 1D-homotopy bases (prior work):** In the almost-toric setting, **M. Symington** ([arXiv:math/0210033](https://arxiv.org/abs/math/0210033), Introduction) already stated that the Lagrangian Chern class vanishes whenever the base has the homotopy type of a one-dimensional complex (see also **N. C. Leung and M. Symington**, [arXiv:math/0312165](https://arxiv.org/abs/math/0312165), after Proposition 3.4).
- **Simple-focus logarithmic normal form (prior work):** [Pelayo and Tang](https://arxiv.org/abs/1803.00998) and [Tang](https://arxiv.org/abs/2401.10881) (equation (3.4)) supply the simple-focus action formula (3), the flat-remainder lifting method in dimension four, and the multiple-pinch counterexamples.
- **What is new here:**
  1. Local lifting for higher-dimensional local symplectic product models across **intersecting simple-focus nodal branches**, reducing a general coupled smooth stratified affine map $h$ to coupled flat remainders lifted simultaneously by the explicit Hamiltonian (4), followed by saturated extension across the full singular fiber (Sections 1–2; exact algebraic bracket and commutation check in [verify.py](verify.py)).
  2. Direct verification of the automorphism sheaf $\mathcal G = \mathcal Z^1/j_*\Lambda$ across elliptic corners and crossing simple-focus strata for this product class (Section 3), connecting it to Zung's global classification theorem.
  3. An explicit locally finite dual-tree cochain proof with unrestricted supports (Section 4) establishing $H^2(B, j_*\Lambda) = 0$ and $H^2(B;\mathbb R) = 0$ on arbitrary (not necessarily finite-type) noncompact surfaces or surfaces with boundary and locally finite sets of distinct simple nodes.

## Reproduction

Run `python3 -B verify.py` (Python 3 standard library only; captured output in [check.txt](check.txt)). It verifies exact rational Poisson commutation of the four actions, exact commutation of coupled smooth coefficients $b_1, b_2$ with all four actions, and the exact bracket identities for equation (4) at 256 grid points.

## Sources

- [N. T. Zung, Symplectic Topology of Integrable Hamiltonian Systems, II: Topological Classification](https://arxiv.org/abs/math/0010181) (Theorems 1.5 and 4.7, Sections 2.3 and 4.5) for the Lagrangian class, exact sequence, and realization.
- [M. Symington, Four dimensions from two in symplectic topology](https://arxiv.org/abs/math/0210033) (Introduction) and [N. C. Leung and M. Symington, Almost toric symplectic four-manifolds](https://arxiv.org/abs/math/0312165) (after Proposition 3.4) for the almost-toric vanishing statement over bases with the homotopy type of a one-dimensional complex.
- [J. Palmer, Integrable systems with symmetries: toric, semitoric, and beyond](https://arxiv.org/abs/2510.05337) (Remark 4.15) for the base-determination problem.
- [X. Tang, Classifying affine structures with focus-focus singularities](https://arxiv.org/abs/2401.10881) (equation (3.4)), [Á. Pelayo and X. Tang, Vũ Ngọc's Conjecture on focus-focus singular fibers with multiple pinched points](https://arxiv.org/abs/1803.00998), and [X. Tang, A note on the symplectic classification of almost-toric systems](https://arxiv.org/abs/2410.08175).

Text and data CC BY 4.0. Code Apache-2.0.
