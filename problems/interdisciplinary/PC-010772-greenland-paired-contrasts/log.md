# Research log for PC-10772

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The comparison separates increases in individual contrast energies from changes of cross-site agreement. The complete screen led to a follow-up of DO-1 at the 20-year scale, varying the representation of NGRIP and the null symmetry across adjacent pairs. The follow-up uses the same underlying archives and is exploratory.

## Verification

The age arrays, sheet indices and isotope columns were compared against the pinned data source. The contrasts use disjoint blocks and pair them from opposite ends. The exact grouped sign enumeration reproduces the individual binomial calculation at group size one. Repeating the remote run after fixing the CSV line endings produced identical printed statistics. Large differences between shifts and the conditional nature of the tails are part of the result.

## Scope

Exploratory reanalysis of published measurements. The signal is conditional on the chronology and processing. Its sensitivity, uneven replication in other cores and the conditional assumptions of the statistical test prevent a causal regional attribution. It does not establish a bifurcation.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010772/)

- [Hummel, Boers and Rypdal (2025)](https://esd.copernicus.org/articles/16/2035/2025/), [their source and data attribution](https://github.com/hummelsumm/do_ews_across_greenland/tree/6ac0b246728907c0e9302a444855ab3511e10c43), [observation files](https://github.com/hummelsumm/do_ews_across_greenland/tree/6ac0b246728907c0e9302a444855ab3511e10c43/ice_core_data) and [age conventions](https://github.com/hummelsumm/do_ews_across_greenland/blob/6ac0b246728907c0e9302a444855ab3511e10c43/data_and_functions.jl).
- [NGRIP](https://doi.org/10.1038/nature02805), [Gkinis et al. on NGRIP](https://doi.org/10.1016/j.epsl.2014.08.022), [NEEM isotope measurements](https://doi.org/10.1594/PANGAEA.925552), [Seierstad et al.](https://doi.org/10.1016/j.quascirev.2014.10.032) and [Rasmussen et al.](https://doi.org/10.1016/j.quascirev.2014.09.007) for the aligned records. [Boers (2018)](https://doi.org/10.1038/s41467-018-04881-7) for the onset convention.
- [Climate-state dependence of ice-core noise](https://doi.org/10.1029/2025GL116529) is a reason to separate within-site amplitude from agreement.

## Prior work on this problem

The multi-core study by Hummel, Boers and Rypdal compares trends in separate records. Here each observation is a matched pair of cross-site contrasts and the main comparison is a change in agreement. I found no earlier solution submission on this card.
