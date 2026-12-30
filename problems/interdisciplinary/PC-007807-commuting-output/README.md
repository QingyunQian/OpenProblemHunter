# PC-7807 · Boundary sensitivity of the British commuting intervention

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007807/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14228#issuecomment-8210517134) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/20ab83d344796341961db44c921d22f465fabfec/problems/interdisciplinary/PC-007807-commuting-output)

**Partial result.** Merging London before reassignment yields a British exponent shift of −0.04130 (1.06317 to 1.02187). It exceeds both paired half-widths, 0.01708 and 0.01407, but neither baseline half-width. The original district shift was −0.08666.

One London unit and local authorities elsewhere, with fixed residence and calibrated production. A full functional urban-area crosswalk remains open.

Existing work models spatial interactions, predictive commuter inputs and commuting equilibrium. This calculation combines measured bilateral worker conservation with independent production restrictions and endogenous destination sorting, then tests baseline and paired uncertainties for the exponent and district-level changes. The revision distinguishes two orders of aggregation, reconserves labor and refits each uncertainty comparison.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B merge.py with NumPy and SciPy on the supplied district table. Compare [merge.txt](merge.txt). For the underlying source workbooks and data terms, run `python3 verify.py` in a writable directory with Python 3.10+, NumPy, SciPy, xlrd 2 and curl. The script fetches the public workbooks if absent, checks their digests, verifies the crosswalk and employment accounting and recomputes [the district table](districts.csv), fits, uncertainty comparisons and endpoint checks. Keep `uk.xlsx` and `gva.xls` to repeat offline. Third-party input data retain their original terms. Contains public sector information from the Office for National Statistics and Census data distributed by Greater London Authority, licensed under the Open Government Licence where applicable.



## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-007807/)

[GLA WU01UK catalogue](https://ckan.publishing.service.gov.uk/dataset/place-of-residence-by-place-of-work-local-authority1) · [GLA workbook](https://data.london.gov.uk/download/29jjq/04761f51-f805-4153-8570-b559a745c960/place-residence-place-work-local-authorities-uk-2011.xlsx) · [ONS catalogue](https://www.ons.gov.uk/economy/grossvalueaddedgva/datasets/regionalgvaibylocalauthorityintheuk) · [ONS 1997–2015 workbook](https://www.ons.gov.uk/file?uri=/economy/grossvalueaddedgva/datasets/regionalgvaibylocalauthorityintheuk/1997to2015/regionalgvaibylainuk.xls) · [UK 2011 share](https://fred.stlouisfed.org/data/LABSHPGBA156NRUG) · [Department for Transport review](https://assets.publishing.service.gov.uk/media/6706522a3b919067bb482e7e/dft-agglomeration-transport-appraisal-new-developments-research-directions.pdf) · [Altmann](https://arxiv.org/abs/2006.14140) · [Commuting network effect](https://publications.pik-potsdam.de/pubman/item/item_26151_2/component/file_26352/26151oa.pdf?mode=download#page=3) · [Intercity mobility networks](https://www.sciencedirect.com/science/article/abs/pii/S0264275126006062) · [Monte et al.](https://pubs.aeaweb.org/doi/10.1257/aer.20151507)

Text and data CC BY 4.0. Code Apache-2.0.
