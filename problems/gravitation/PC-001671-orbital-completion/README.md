# PC-1671 · A cut-calibrated orbital completion of the anti-holomorphic Bramson charge

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1671) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Revision log](log.md) · [Revision-1 trajectory](trace/revision_1_trajectory_redacted.jsonl)

The raw anti-holomorphic Bramson charge contains an orbital ambiguity. The Pauli–Lubanski limit determines the spin class. A projected boost moment of the tangential Sen spin connection and induced shear selects the missing orbital data; on an arbitrary smooth cut $u'=F(x')$ in a Bondi–Sachs system (not necessarily $u'=\text{const}$), decomposing the boost generator into its cut-tangent and normal parts defines the boost charge directly on the outgoing null hypersurface $\mathcal N_{\mathcal S}$ of the cut (Eq. (1')). Under any finite Poincaré translation $a^\mu=(a^0,\mathbf a)$, the two-surface geometric limit $G'_i$ on $\mathcal N_{\mathcal S}\cap\{r'=\text{const}\}$ is proved invariant for arbitrary smooth non-axisymmetric shear while the normal momentum pairing shifts identically by $-E\mathbf a+a^0\mathbf p$, yielding $\mathcal J'=\mathcal J-a\wedge P$ without adding a translation charge by rule. This uses a marked Bondi cut and the full surface spin geometry; it makes no assertion of invariance under arbitrary changes of cut or of a unique electromagnetic large-gauge charge.

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py` using Python 3 with SymPy. The script verifies the projected connection coefficient, the non-constant-cut normal multiplier identity $\tau_i[F]=F_0 n_i+F_i$, all 9/9 non-axisymmetric geometric null-cone shift integrals vanishing identically on $S^2$, the exact finite-translation Schwarzschild Bondi pullback ($N'_x=-3Ma$, $k'_z=-Ma$), and the orbital removal and Poincaré cocycle identities.

## Sources and scope

- [Szabados, On certain quasi-local spin-angular momentum expressions for large spheres near the null infinity](https://arxiv.org/abs/gr-qc/0109047), §§4–5, and [published correction](https://doi.org/10.1088/0264-9381/19/8/501), for the original ambiguity, spin limit and BMS generators.
- [Chen, Keller, Wang, Wang and Yau](https://arxiv.org/abs/2102.03221), Eqs. (1.2)–(1.3) and §2.1, for the classical charge normalization and Bondi expansion. The new prescription combines the surface connection projection with the spinorial finite-radius orbital correction.
- [Keller, Wang and Yau](https://arxiv.org/abs/1811.02383) concern isometric embeddings. The [earlier catalog challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/9516) corrected bibliographic metadata.

Text and data CC BY 4.0. Code Apache-2.0.
