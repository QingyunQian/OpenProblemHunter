# PC-15966 · Conditional finite-frequency velocity to attenuation ratio for a power-law density

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15966) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** The addition is a finite-frequency principal-value ratio conditional on the density exponent s. At 0.5 GHz with illustrative s = 0.10 it gives 1.351 at 0.50 K and 1.097 for the two-endpoint log slope between 0.02 and 0.50 K. These examples do not reproduce a 40% excess.

The exclusion mechanism is prior work. No independent thermal exponent or matched attenuation and velocity fit on the same material has been established here. The origin of the reported 40% discrepancy stays open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9859#issuecomment-8114308700) identified [Churkin, Gabdank, Burin and Schechter (2013), Sec. II.2, Eqs. (13)–(19) and Appendix B](https://arxiv.org/abs/1307.0868), [the attenuation window](https://doi.org/10.1103/PhysRevB.14.1660) and the frequency issue. See also [the velocity experiment](https://doi.org/10.1103/PhysRevLett.37.1248).

## Reproduction

Run `python3 -B verify.py` with SciPy. The [table](revised.txt) includes inversions of the predicted mismatch.

## Sources

[Yu and Carruzzo, Eqs. 19–20](https://arxiv.org/abs/2101.02787), [Churkin et al.](https://arxiv.org/abs/2002.02877), [internal-stress alternative](https://arxiv.org/abs/2509.04986).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9859#issuecomment-8114308700) · [Revised argument](proof.md)
