# PC-5806 · A calibrated cube residual for inner dwarf rotation curves

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005806/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The observable is the normalized noncircular residual of spectral-peak velocities in four deprojected rings. A calibration on 576 mock cubes and evaluation on 576 views of separate disks gives 81 false accepts among 286 bad curves and 28 false rejects among 290 good ones. The release includes the maps used for an independent label-blind visual baseline.

Run `python3 -B verify.py` using Python 3.12 with NumPy and SciPy in a writable directory. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Confronting the Diversity Problem](https://arxiv.org/abs/2404.16247), section 4.1, discusses visual indicators and their failures. The two-map baseline is specified here.
* [Dado et al.](https://arxiv.org/abs/2512.11033) examine disequilibrium using dynamical quantities. This benchmark instead computes selection features directly from synthetic measured cubes.

Text and data CC BY 4.0. Code Apache-2.0.
