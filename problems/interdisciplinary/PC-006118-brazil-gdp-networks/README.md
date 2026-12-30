# PC-6118 · Sensitivity of municipal GDP exponents to contact sampling and a constant baseline

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006118/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14176#issuecomment-8210008793) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/65d9dfbca62b392cc150742add6ae92f3f639fc3/problems/interdisciplinary/PC-006118-brazil-gdp-networks)

**Partial result.** No-contact prediction gives gap −0.12235 with city-bootstrap interval [−0.24509,0.01871] and held-out log RMSE 0.61374 versus 0.61113 for a cap of ten. With independent alter sampling the fitted pair exponent crosses the GDP slope near h=0.401.

Partial consistency analysis. The raw pair gap is conditional on sampling. Neither a contact effect nor a specific productivity function is identified.

The Alencar data analysis now includes the constant benchmark, the low prediction error of inverse coverage and a two-alter observation law. See also the attribution correction in #12336.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B null.py for [the new comparison](null.txt) with NumPy and curl. This independently recomputes the null, its interval, and the share slope from the municipal table, using the earlier rounded pair exponent. The original histogram calculations are retained in verify.py with extra diagnostics. They require the separate archive whose download was rate limited during revision. The thinned RMSE is attributed to the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14176#issuecomment-8210008793). No fresh histogram rerun is claimed.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-006118/)

[Alencar et al., study](https://link.springer.com/article/10.1007/s43762-026-00252-x) · [Preprint](https://arxiv.org/pdf/2503.00550) · [Data and variable definitions](https://zenodo.org/records/15359949) · [IBGE Cascavel](https://www.ibge.gov.br/cidades-e-estados/ce/cascavel.html) · [Upheld attribution challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/12336)

Text and data CC BY 4.0. Code Apache-2.0.
