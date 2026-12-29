# PC-14446 · A lifting criterion for products of simple focus and elliptic fibers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014446/) · **Full solution**

For the smooth stratified base and a locally product class of proper fibrations, **every prescribed affine isomorphism lifts locally**. The obstruction to lifting globally is a difference class in $H^1(B,\mathcal Z^1/j_*\Lambda)$. Equation (2) of the proof gives necessary and sufficient group vanishings for the base to determine all realizations with the specified models. In four dimensions the obstruction always vanishes for a noncompact base or a base with boundary, including locally finite sets of distinct simple nodes. The proof also treats intersecting nodal strata in higher-dimensional products by an explicit Hamiltonian lifting simultaneous flat terms.

The theorem uses smoothness transverse to singular strata. It does not attempt to recover arbitrary degenerate germs from affine data. A general descent test is given for other singularity types. An example on punctured three-space shows why global topology matters. Multiple pinches in a single four-dimensional fiber have an independent local obstruction.

## Sources and scope

- [Palmer, Remark 4.15](https://arxiv.org/pdf/2510.05337#page=26) discusses the determination problem and the choice of base data.
- [Tang, equation (3.4) and classification](https://arxiv.org/pdf/2401.10881#page=10) supplies the simple logarithmic action formula, the simple semitoric precedent and the multiple-pinch warning.
- [Pelayo and Tang](https://arxiv.org/abs/1803.00998) develop the use of translations, local focus lifts and flat remainders. [Tang on compact almost-toric systems](https://arxiv.org/abs/2410.08175) treats classification using additional invariants.
- [Leung and Symington](https://arxiv.org/abs/math/0312165) give the almost-toric background. The present comparison lifts the specified smooth affine map including at nodes. It allows noncompact bases, and in product models there can be couplings in the prescribed map even though each local fibration is a product.
- [Exact finite check](verify.py) tests the signs and cross terms in (4).

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
