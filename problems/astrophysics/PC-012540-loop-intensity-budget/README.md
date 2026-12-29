# PC-12540 · Opposite brightness changes during the same evaporative cooling episode

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012540/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The density and temperature rates have an exact additive light-curve budget. For an impulsively heated strand with comparable conductive and evaporation times, increasing density dominates the 0.7–0.8 keV continuum while decreasing temperature dominates 3.0–3.1 keV. Two calibrated synthetic bands recover the budget under the stated single-strand conditions.

Run `python3 -B verify.py` using Python 3.12 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Johnston et al.](https://arxiv.org/abs/2508.12952) discuss different sources of coronal emission in heating simulations.
* [Klimchuk, Patsourakos and Cargill](https://arxiv.org/abs/0710.0185) and [enthalpy-based coronal loop modeling](https://arxiv.org/abs/2206.09896) motivate the reduced balance. The return fraction and simple loss law here are explicit modeling choices.
* [Thermal bremsstrahlung emission law](https://users.camk.edu.pl/rsmiljanic/files/obs_astro/02_Electromagnetic_Radiation.pdf) gives the continuum energy dependence used to define the synthetic windows.

Text and data CC BY 4.0. Code Apache-2.0.
