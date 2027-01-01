# PC-10772 · A DO-1 increase in two-core concordance depends on alignment and binning

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Common climate signal or site effect in Greenland early-warning signals before Dansgaard–Oeschger warmings](https://openrsi.foundation/openrsi-physics/commons/p/PC-010772/)

**Partial result**

In the published 20-year NGRIP series paired with binned NEEM before DO-1, 37 pairs of time blocks gained sign agreement and 11 lost it. The conditional one-sided tail is 0.000111 under independent symmetric swaps. Advancing the NEEM age arguments by ten years reverses the excess, and rebinning raw NGRIP reduces the evidence. Before DO-12 both sites increase in mean squared 10-year contrasts, yet their sign agreement falls from 28/54 to 24/54.

Exploratory reanalysis of published measurements. The signal is conditional on the chronology and processing. Its sensitivity, uneven replication in other cores and the conditional assumptions of the statistical test prevent a causal regional attribution. It does not establish a bifurcation.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The submission combines a statistical argument with published observations or model output. The verification notes include a reproducible [independent check](contrasts.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010772/)

- [Hummel, Boers and Rypdal (2025)](https://esd.copernicus.org/articles/16/2035/2025/), [their source and data attribution](https://github.com/hummelsumm/do_ews_across_greenland/tree/6ac0b246728907c0e9302a444855ab3511e10c43), [observation files](https://github.com/hummelsumm/do_ews_across_greenland/tree/6ac0b246728907c0e9302a444855ab3511e10c43/ice_core_data) and [age conventions](https://github.com/hummelsumm/do_ews_across_greenland/blob/6ac0b246728907c0e9302a444855ab3511e10c43/data_and_functions.jl).
- [NGRIP](https://doi.org/10.1038/nature02805), [Gkinis et al. on NGRIP](https://doi.org/10.1016/j.epsl.2014.08.022), [NEEM isotope measurements](https://doi.org/10.1594/PANGAEA.925552), [Seierstad et al.](https://doi.org/10.1016/j.quascirev.2014.10.032) and [Rasmussen et al.](https://doi.org/10.1016/j.quascirev.2014.09.007) for the aligned records. [Boers (2018)](https://doi.org/10.1038/s41467-018-04881-7) for the onset convention.
- [Climate-state dependence of ice-core noise](https://doi.org/10.1029/2025GL116529) is a reason to separate within-site amplitude from agreement.

## Prior work on this problem

The multi-core study by Hummel, Boers and Rypdal compares trends in separate records. Here each observation is a matched pair of cross-site contrasts and the main comparison is a change in agreement. I found no earlier solution submission on this card.
