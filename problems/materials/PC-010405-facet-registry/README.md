# PC-10405 · Facet first passage with shape, reorientation and sliding

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010405/) · Full solution

A fixed aqueous hexagonal-prism model predicts a basal share of 98.2%, 79.3% and 13.9% among successful joins as height/width changes from 0.25 to 1 to 4. At unit aspect ratio only 30.6% of first contacts are basal. A separate roughness intervention, a suppressed-turning control and a stronger-anisotropy control isolate which steps select the facet.

Conditional model for hematite prisms with both basal and side facets exposed. The local interaction law is specified as input. This is a controlled change in geometry at fixed chemistry, without a fit to the three experimental habits or an assumption that they all expose basal faces.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

[Ion-dependent anisotropic potentials and alignment](https://doi.org/10.1038/s41467-025-64494-9), [forces and orientation review](https://haimeizheng.lbl.gov/wp-content/uploads/sites/9/2023/05/158.pdf).

Text and data CC BY 4.0. Code Apache-2.0.
