# PC-4209 · Finite-time leakage of shear polarization in strong Alfvénic interactions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004209/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A pressure-gradient budget gives a shellwise persistence condition. For an anisotropic packet family at fixed strong interaction strength the pseudo fraction is quadratic in aspect ratio to leading order. A 3D incompressible MHD calculation measures both the leaked power and the separately variable shear-projected velocity–magnetic correlation over one interaction time.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Oughton and Matthaeus](https://arxiv.org/pdf/2006.04677) discuss the restriction to toroidal fluctuations. [Maron and Goldreich](https://arxiv.org/pdf/astro-ph/0012491) already found weak slow-mode generation from a shear-only cascade. The claim here is the finite-time pressure criterion and aspect-ratio expansion, with reproducible measurements for specified packet ensembles.

Text and data CC BY 4.0. Code Apache-2.0.
