# PC-12982 · Operator coverage and the area elasticity of sampled telephone degree

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012982/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14180#issuecomment-8229382765) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8a861dc5ab34526e793f43504a2730dc52937b64/problems/interdisciplinary/PC-012982-brazil-contact-area)

**Partial result.** In 99 municipalities the raw size slope 0.205 reverses to −0.085 after inverse-share scaling. The IBGE area slope at fixed size moves from −0.041 to −0.105. A single power of coverage cannot annul both fitted slopes.

Conditional comparisons of sampled telephone degree only. The actual close-contact level per resident and its agreement with the predicted 3.389 remain undetermined.

I identify the joint region and log-share adjustment underlying the bootstrap interval and distinguish it from the invariance of the slope within a fixed design.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy, SciPy and curl in a writable directory. The two original sources are checked by SHA-256. See [output](check.txt). Only the default IBGE calculation is used. The optional MapBiomas extension belongs to the earlier version.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012982/)

[Alencar et al., study](https://link.springer.com/article/10.1007/s43762-026-00252-x) · [Preprint](https://arxiv.org/pdf/2503.00550) · [Data and variable definitions](https://zenodo.org/records/15359949) · [IBGE Cascavel](https://www.ibge.gov.br/cidades-e-estados/ce/cascavel.html) · [IBGE release](https://www.ibge.gov.br/geociencias/organizacao-do-territorio/tipologias-do-territorio/15789-areas-urbanizadas.html?edicao=35569&t=downloads) · [Mapping description](https://www.ibge.gov.br/apps/areas_urbanizadas/pdf/Informativo_Areas_Urbanizadas_do_Brasil_2019.pdf) · [Municipal workbook](https://geoftp.ibge.gov.br/organizacao_do_territorio/tipologias_do_territorio/areas_urbanizadas_do_brasil/2019/Tabelas/areas_por_recorte_territorial_2019.xlsx) · [Deppman et al., area model](https://portal.if.usp.br/grenac/sites/portal.if.usp.br.ifusp/files/Urban%20Caos.pdf) · [Close-contact equation](https://arxiv.org/pdf/2412.14134) · [MapBiomas annual urbanization](https://brasil.mapbiomas.org/iniciativas-e-produtos/cobertura-e-uso-da-terra/areas-urbanizadas/urbanizacao-anual/) · [Collection 11 statistics](https://brasil.mapbiomas.org/downloads/estatisticas/) · [Municipal archive](https://drive.google.com/uc?id=1otOqymHuixvkRGVl65zTTNyfaHo46Gqk&export=download)

Text and data CC BY 4.0. Code Apache-2.0.
