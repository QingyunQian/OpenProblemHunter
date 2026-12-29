# PC-12982 · Occupied area and contact degree in Brazil

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012982/) · **Full solution**

On 99 large Brazilian municipalities the elasticity of distinct local phone contacts in urbanized area at fixed population is −0.04135. Regional adjustments weaken evidence against zero. The direct same-sample level comparison gives 3.389 predicted versus 6.429 measured for a population-weighted contact proxy. This tests the specified phone metric. Intimate ties are not identified.

Run `python3 verify.py` with NumPy, SciPy and curl in a writable directory. Tested with NumPy 2.2.6 and SciPy 1.15.3. The first run downloads and checks the [municipal phone table](https://zenodo.org/records/15359949) and [IBGE workbook](https://geoftp.ibge.gov.br/organizacao_do_territorio/tipologias_do_territorio/areas_urbanizadas_do_brasil/2019/Tabelas/areas_por_recorte_territorial_2019.xlsx), then retains both in the current directory for offline runs. It prints code and name checks, area sums, fits, paired intervals, matched-pair estimates and robustness checks. Third-party data retain their original terms and are obtained directly from source.

For a second urban mask matched to the 2013 call year, run `python3 verify.py --map`. This additionally fetches the public [MapBiomas Brazil Collection 11 municipal ZIP](https://drive.google.com/uc?id=1otOqymHuixvkRGVl65zTTNyfaHo46Gqk&export=download) (about 75 MB), verifies its digest, and streams the spreadsheet XML. If the host changes its delivery form, the same archive can be saved as `map.zip` from the [statistics page](https://brasil.mapbiomas.org/downloads/estatisticas/), entry Biomas, Estados e Municípios, Cobertura 30m, Coleção 11. The MapBiomas data are CC BY 4.0.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
