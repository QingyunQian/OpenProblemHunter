# PC-13507 · Coherent return cycles of pinned droplets in ballistic Coulomb drag

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013507/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

I obtain a vanishing linear drag contribution as T goes to zero for a regular, off-resonant coherent pinned-droplet cycle in the ballistic Fermi-liquid regime. The connected two-layer process has linear drag proportional to T² and zero-temperature force cubic in drive. A worked finite-size vertex separates coherent interference from diffuse scattering and gives the density, action and separation dependence.

Run `python3 -B verify.py` with NumPy and SciPy. This calculation isolates the cycle contribution at weak screened interlayer coupling. Other mechanisms for residual drag are explicitly distinguished.

## Sources and scope

- [Spivak and Kivelson, Sec. IX.3(c) and Fig. 10](https://arxiv.org/pdf/cond-mat/0510422) describe the pinned quantum cycle and proposed voltage bias.
- [Narozhny and Levchenko](https://arxiv.org/abs/1505.07468) review Coulomb-drag regimes. [Levchenko and Kamenev](https://arxiv.org/abs/0710.1629) give a separate zero-temperature mechanism at third order in disordered bilayers.

Text and data CC BY 4.0. Code Apache-2.0.
