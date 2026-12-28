# PC-15663 · Uniform tests on noncompact frames and accuracy-independent transfer bounds for k-surface periods

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015663/) · **full solution**

The zero-period kernel is characterized by ordinary uniform approximation of F on the original frame space on the test sets in Theorem A. The test points can all have analytic nonround boundary and lie on noncompact leaves. In each quasicircle stratum use any such set whose closure represents at most countably many boundary classes without a regular C¹ subarc. Approximate by Ub+Vc, the sum of opposite horocycle derivatives of continuous coefficients. Equivalently, impose also the simultaneous bounds (2)–(3) in uniform.md. For each stratum a fixed full-support probability gives zero mass to compact leaves. Both the approximation error in Lᵖ of this law and the uniform error on each prescribed compact test can be made arbitrarily small together, with transfer norms bounded by C p times the sup norm of F plus the tolerance, for every finite p ≥ 2. On the round stratum there is ordinary uniform approximation everywhere and an exact weak equation with exponentially integrable coefficients. In constant curvature Theorem C also gives a uniform test by the geodesic and one horocycle derivative. Apply the equivalence to a difference for equality of periods.

The tests include the entire round stratum and compact families of nonround curves with regular arcs, with the stated countable allowance. No density of periodic probabilities among all invariant laws on arbitrary rough quasicircles is assumed. The best uniform error on the whole stratum is identified in (3) and Section 3. It is not claimed to vanish on every rough stratum. The bound on the two transfers is in Lᵖ, not in sup norm.

The earlier large-set equation (L) in single-frame.md holds for every continuous F, including F = 1, whenever the measure gives no mass to compact leaves. Its H0 construction there never uses the periods. The new norm test fails for 1 even on a fixed probability giving full mass to noncompact leaves.

The earlier test (2) in proof.md reads the zero-period condition as a large-n limit with a uniform rate. On a compact leaf of area V, T_n F tends to V^(-4) times the integral of F. On noncompact leaves it tends to zero. The error for bounded F is O(||F||_infinity n^(-3/2)). That estimate uses the k-surface geometry essentially only for a uniform injectivity radius and needs no Hölder regularity. It applies to general PSL(2,R) laminations with this property. The bounded four-frame transfer is a separate conclusion.

[Main theorem, bounds and proof](uniform.md) · [Earlier large-set criterion](single-frame.md) · [Supplementary return estimate](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Alvarez, Lowe and Smith, Question 1.10 and §§2.1–2.3](https://doi.org/10.5802/jep.309) for the question, framed action and periods.
- [Survey, §5.3](https://arxiv.org/abs/2502.07626) and [related work](https://arxiv.org/abs/2609.29470) for context.
- [Ravotti, Theorem 2](https://arxiv.org/pdf/2107.02090) for the compact-quotient horocycle estimate.
- [Lusin–Novikov as stated in Theorem 2.2](https://math.berkeley.edu/~weilacher/Borel_LLL_for_finite_asi.pdf) for projections with countable sections.
- [Alvarez, Lowe and Smith, arXiv version](https://arxiv.org/pdf/2412.14389), Theorems 2.2, 2.6, 2.11–2.12 and 2.17, for the bundles, reference action, classification on round curves and equidistributing sequence.
- [Ghosh, Gorodnik and Nevo](https://www.math.uzh.ch/gorodnik/papers/GGN3.pdf#page=25), Theorems 4.5(2) and 4.6(2), for the spectral gap to tensor power implication.
- [Mohammadi and Oh](https://math.berkeley.edu/~amirmo/MC_product.pdf#page=8), Theorem 3.3, the required form of Ratner's unipotent measure classification.
- [Topics in Quasiconformal Mappings](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1986.1/ICM1986.1.ocr.pdf#page=173), background on normalized maps and the Beltrami equation.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
