# PC-5425 · Static response moments for Janus recoil and an independent check of the published seventh-power kernel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5425) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** The a⁷ law, coefficient 1/(27π) in the dilute convention and finite-radius quadratic kernel confirm published results. The additions are a Cartesian static-response formula in P and M_j for regular fixed contrasts and an independent check of the a⁷ versus a⁹ discrepancy.

Partial fixed-material result under bounded static response and an extra domination condition for frequency integration. The same quadratic kernel gives a decade slope about 4.854 for the illustrative dispersive input. This is not a full-contrast prediction for gold.

[Müller and Krüger, Eq. (15)](https://arxiv.org/pdf/1510.08376) give the general small-object power, distinct from their dilute Eq. (16). [Milton et al., Eqs. (5.2b), (5.7a)](https://arxiv.org/pdf/2405.15061) and [the later account, Eq. (5.8)](https://arxiv.org/pdf/2501.17793) give the quadratic kernel and its small-ball limit. The review refers to the corresponding formulas as (35b), (40a) and (21). [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9943#issuecomment-8115498816).

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Quadratures](trace/check.txt).

## Sources

[Müller and Krüger, Eq. 16](https://arxiv.org/abs/1510.08376), [Milton et al., Sec. V](https://arxiv.org/abs/2405.15061), [Reid et al., Eq. 15 and Fig. 3](https://arxiv.org/abs/1708.01985), [silica fit, Table 3](https://doi.org/10.3390/nano11010120).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9943#issuecomment-8115498816) · [Revised argument](proof.md)
