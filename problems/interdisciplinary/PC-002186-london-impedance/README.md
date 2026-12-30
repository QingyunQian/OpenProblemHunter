# PC-2186 · Sensitivity of London commuting predictions to radial controls and within-zone allocation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002186/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14168#issuecomment-8210004409) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2562f72e16a0c9bd8953ceced31416d08be4f192/problems/interdisciplinary/PC-002186-london-impedance)

**Partial result.** Adding centroid road length to log distance and bank indicator improves held-out loss by 0.00288. Including squared log distance reverses the gain to −0.00067. Under uniform polygon allocation the latter gain is +0.00095.

This is a predictive sensitivity analysis. It identifies neither the infrastructure exponent nor a causal road mechanism.

Following the review, I withdraw the conditional road claim and cross two flexible baselines with three spatial resolutions. The census parsing is shared with PC-2185.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy, SciPy, curl and pdftotext. Four inputs are downloaded and checked by hash. Compare [output](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002186/)

[ONS 2001 metadata](https://data.london.gov.uk/dataset/borough-commuting-patterns-census-2001-2npwx) · [SWS103 CSV](https://data.london.gov.uk/download/2npwx/4cef117c-e259-4066-a580-46a45f219368/commuting-patterns-borough.csv) · [ONS 2011 metadata](https://data.london.gov.uk/dataset/place-of-residence-by-place-of-work-local-authority-29jjq) · [WU01UK XLSX](https://data.london.gov.uk/download/29jjq/04761f51-f805-4153-8570-b559a745c960/place-residence-place-work-local-authorities-uk-2011.xlsx) · [Fixed polygons](https://raw.githubusercontent.com/radoi90/housequest-data/master/london_boroughs.geojson) · [DfT RDL0202a](https://assets.publishing.service.gov.uk/government/uploads/system/uploads/attachment_data/file/71279/tsgb-2012.pdf) · [TfL §3.64–65](https://content.tfl.gov.uk/stt-socio-economic-year-2-final-report-may-2024.pdf) · [Urban scaling review](https://arxiv.org/abs/2111.08365) · [Molinero and Thurner](https://arxiv.org/abs/1908.07470) · [Street centrality](https://arxiv.org/abs/2502.12006)

Text and data CC BY 4.0. Code Apache-2.0.
