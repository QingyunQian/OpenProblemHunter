# PC-1671 · A cut-calibrated orbital completion of the anti-holomorphic Bramson charge

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1671) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Revision log](log.md) · [Revision-1 trajectory](trace/revision_1_trajectory_redacted.jsonl)

For a fixed marked cut, a boost moment of the two-surface connection and shear completes the spin class of the anti-holomorphic Bramson integral. In the translated chart the cut mass aspect is the restricted mass plus one quarter of the difference between the double divergence after restriction of the shear and the restriction of its double divergence. This supplies the Bondi momentum even with nonzero news. For Poincaré cuts the finite-sphere version uses the Dougan–Mason momentum. The limiting geometric term is unchanged under translations and the normal part gives the shift −E a + a⁰ p, hence the completed bivector transforms by subtraction of a ∧ P. Higher moments on general graphs use asymptotic data. This is a gravitational prescription with no assertion of invariance under changes of physical cut.

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py` using Python 3 with SymPy. The script verifies the projected connection coefficient, the non-constant-cut normal multiplier identity $\tau_i[F]=F_0 n_i+F_i$, all 9/9 non-axisymmetric geometric null-cone shift integrals vanishing identically on $S^2$, the exact finite-translation Schwarzschild Bondi pullback ($N'_x=-3Ma$, $k'_z=-Ma$), and the orbital removal and Poincaré cocycle identities. A time-dependent shear tests the graph correction to both energy and momentum.

## Sources and scope

- [Flanagan and Nichols](https://arxiv.org/abs/1510.03386), Eqs. (2.18a,b), for the infinitesimal transformation of mass and shear.
- [Chen, Wang, Wang and Yau](https://arxiv.org/abs/2305.04617), Theorems 3.1 and 3.2, for the finite mass and modified mass transformation laws.

- [Szabados, On certain quasi-local spin-angular momentum expressions for large spheres near the null infinity](https://arxiv.org/abs/gr-qc/0109047), §§4–5, and [published correction](https://doi.org/10.1088/0264-9381/19/8/501), for the original ambiguity, spin limit and BMS generators.
- [Chen, Keller, Wang, Wang and Yau](https://arxiv.org/abs/2102.03221), Eqs. (1.2)–(1.3) and §2.1, for the classical charge normalization and Bondi expansion. The new prescription combines the surface connection projection with the spinorial finite-radius orbital correction.
- [Keller, Wang and Yau](https://arxiv.org/abs/1811.02383) concern isometric embeddings. The [earlier catalog challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/9516) corrected bibliographic metadata.

Text and data CC BY 4.0. Code Apache-2.0.
