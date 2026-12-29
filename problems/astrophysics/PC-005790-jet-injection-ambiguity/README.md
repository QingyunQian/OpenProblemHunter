# PC-5790 · Sharp bounds on where a limb-brightened jet injects its electrons

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005790/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For a specified segment, band and diffusion law, identical projected linear Stokes maps and kinematics admit every outer-layer power fraction from zero to unity. The transport solution gives both the source profiles and the additional interface flux measurement needed for recovery.

Run `python3 -B verify.py` using Python 3.12 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Kim et al.](https://arxiv.org/abs/1805.02478) give an M87 lane contrast and kinematic example. [Walker et al.](https://arxiv.org/abs/1802.06166) discuss M87 polarization and motion. [Glaser et al.](https://arxiv.org/abs/2603.26239) investigate anisotropy in Centaurus A. [Hardcastle](https://arxiv.org/abs/1306.1640) studies synchrotron and inverse-Compton emission for varying particle and field distributions. [Laing's radiation notes](https://www-astro.physics.ox.ac.uk/~pfr/hea/hea_lecture3.pdf) summarize the radiative conventions. The two-zone transport solutions and recovery trials use synthetic inputs.

Text and data CC BY 4.0. Code Apache-2.0.
