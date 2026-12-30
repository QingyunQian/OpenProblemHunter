# PC-14270 · A wall-normal polymer torque that scalar stretching suppression misses

**Partial result.** For spatially fluctuating wall anisotropy, the relative scalar-fit error in the normal vorticity budget tends to one for almost every fixed tangent orientation under the stated regularity assumptions. This concerns diagonal stresses in the wall frame. Shear can generate them. No separation of elongational from shear-generated torque, finite-distance failure region, or numerical Wi range is established.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014270/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For the normal-stress versus shear-stress split in an orthonormal wall frame, I obtain a wall spectrum and a lower bound on the relative error of scalar suppression. In a channel with spatially varying wall polymer anisotropy, almost every fixed tangent-frame orientation gives relative error tending to one in the wall-normal vorticity budget. This failure holds for every finite Wi with the stated regularity and nondegeneracy, including above coil–stretch. I give sufficient conditions directly in terms of wall shear.

Run `python3 -B verify.py` with SymPy. This is a local budget analysis. It does not assign an empirical thickness in wall units.

## Sources and scope

- [Bos, Shao, Wu and Fang, especially Eq. (2.1)](https://arxiv.org/pdf/2508.15349) propose scalar suppression plus a vorticity multiplier.
- [Strong polymer-turbulence interactions in viscoelastic turbulent channel flow](https://arxiv.org/pdf/1003.5331) gives a FENE-P channel formulation and near-wall vorticity and stress statistics.
- [Statistics of polymer extensions in turbulent channel flow](https://arxiv.org/pdf/1011.3766) distinguishes finite-extension and Hookean models around the coil–stretch transition.

Text and data CC BY 4.0. Code Apache-2.0.
