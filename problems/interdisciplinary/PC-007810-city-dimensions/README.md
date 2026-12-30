# PC-7810 · A common-grid comparison of street and population dimensions in Morocco and Spain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007810/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14249#issuecomment-8210788228) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e30754a66b53dc5c6c8492ff188be86bcc03e2a9/problems/interdisciplinary/PC-007810-city-dimensions)

**Partial result.** Using the same raster estimator, means above the 500,000 population threshold are 0.78475 in Morocco and 0.74970 in Spain. Raising the gridded height maxima by 8 percent changes the Moroccan mean to 0.79018.

Partial same-estimator comparison only. Placement relative to the published 0.79–0.86 band is undetermined. The Spanish estimate misses the published value of about 0.82.

I distinguish maxima of cell averages from maximum building levels and give an explicit monotone sensitivity calculation and country-specific crossing thresholds.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py on the archived boxes.csv with NumPy and SciPy. See [output](check.txt). No new raw raster extraction was used. Geodata credits to Geoff Boeing, OpenStreetMap contributors and European Commission JRC, GHSL. Upstream terms remain applicable.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-007810/)

[Molinero and Thurner, Supplement Eq. 13](https://arxiv.org/pdf/1908.07470) · [Brazilian centrality study](https://arxiv.org/abs/2502.12006) · [Boeing](https://journals.sagepub.com/doi/full/10.1177/23998083261446991) · [Code and UCDB input link](https://github.com/gboeing/street-network-models) · [UCDB input archive](https://drive.usercontent.google.com/download?export=download&id=1UrHub0mX0LwybpEOKmwHgEvUgrMj0C7y&confirm=t) · [Harvard Dataverse indicators](https://dataverse.harvard.edu/api/access/datafile/11058506) · [Indicator metadata](https://dataverse.harvard.edu/api/access/datafile/11058507) · [Morocco edges](https://dataverse.harvard.edu/api/access/datafile/10962149) · [Spain edges](https://dataverse.harvard.edu/api/access/datafile/10962235) · [GHS-POP](https://registry.opendata.aws/ghs-pop/) · [GHS-BUILT-H](https://registry.opendata.aws/ghs-built-h/)

Text and data CC BY 4.0. Code Apache-2.0.
