# PC-11282 · A weak-jet selection function from matched solar-wind injections

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011282/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For a three-scatter jet test on a fixed synthetic reference population, 58.10% of true injections fail recovery in 507 NASA OMNI hour blocks. The range is 97.51% to 16.57% from 5° to 120° shear. This measures jet-stage completeness at specified sampling and does not infer an unconditional occurrence rate.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* We acknowledge NASA's Space Physics Data Facility, OMNI and the contributing solar-wind teams. [One-minute SPDF monthly files](https://spdf.gsfc.nasa.gov/pub/data/omni/high_res_omni/monthly_1min/), [fixed widths](https://spdf.gsfc.nasa.gov/pub/data/omni/high_res_omni/hroformat.txt), [OMNI documentation](https://omniweb.gsfc.nasa.gov/html/HROdocum.html). Run with network access or set `JET_DATA_DIR` to a read-only directory containing `omni_min202005.asc` and `omni_min202405.asc`. The code checks the combined SHA256 of the original files in that order. Upstream revisions can require archived copies. The source files remain with SPDF.
* [Fargette et al.](https://discovery.ucl.ac.uk/id/eprint/10173104/1/Fargette_2023_aa46043-23.pdf) and [Eriksson et al.](https://iopscience.iop.org/article/10.3847/1538-4357/ad25f0/meta) motivate the selection question. The detected-jet calibration is taken from the official problem's settled evidence and the [indexed abstract](https://www.alphaxiv.org/pt/abs/2611.02199). No spacecraft catalog is reproduced.

Text and data CC BY 4.0. Code Apache-2.0.
