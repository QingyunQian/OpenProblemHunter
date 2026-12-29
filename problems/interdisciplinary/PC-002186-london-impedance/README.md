# PC-2186 · Road length, workplace counts and London commuting attenuation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002186/) · **Full solution**

For 2011 interzone commuting, distance beats cumulative roads in all eight spatial holdouts and a disjoint workplace proxy in seven. At comparable distances the independent coefficient of road supply favors accessibility. The workplace effect depends on the opportunity measure.

Run [verify.py](verify.py) in a writable directory with Python 3, NumPy, SciPy, curl and Poppler's pdftotext. Use single-threaded BLAS. It downloads missing public inputs, checks their SHA-256 digests, extracts data, fits the models and prints geographic deletion diagnostics. A positive gain for a pair of models means the second has lower predictive loss. Original files retain their respective terms.

[ONS 2001 metadata](https://data.london.gov.uk/dataset/borough-commuting-patterns-census-2001-2npwx) · [SWS103 CSV](https://data.london.gov.uk/download/2npwx/4cef117c-e259-4066-a580-46a45f219368/commuting-patterns-borough.csv) · [ONS 2011 metadata](https://data.london.gov.uk/dataset/place-of-residence-by-place-of-work-local-authority-29jjq) · [WU01UK XLSX](https://data.london.gov.uk/download/29jjq/04761f51-f805-4153-8570-b559a745c960/place-residence-place-work-local-authorities-uk-2011.xlsx) · [Fixed polygons](https://raw.githubusercontent.com/radoi90/housequest-data/master/london_boroughs.geojson) · [DfT RDL0202a](https://assets.publishing.service.gov.uk/government/uploads/system/uploads/attachment_data/file/71279/tsgb-2012.pdf) · [TfL §3.64–65](https://content.tfl.gov.uk/stt-socio-economic-year-2-final-report-may-2024.pdf) · [Urban scaling review](https://arxiv.org/abs/2111.08365) · [Molinero and Thurner](https://arxiv.org/abs/1908.07470) · [Street centrality](https://arxiv.org/abs/2502.12006)

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
