# PC-14722 · When anisotropic fields preserve or split the two diffusion exponents

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014722/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Two solenoidal field families with the same mean field, rms fluctuations and scattering law give different energy dependences of the transverse-to-parallel diffusion ratio. A kinetic cell calculation bounds finite mean-free-path corrections and tests two guide fractions at four energies.

Run `python3 -B verify.py` using Python 3.12, NumPy 2.2.6 and SciPy 1.15.3 (sph_harm_y requires SciPy 1.15 or newer). The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Verscharen et al.](https://discovery.ucl.ac.uk/id/eprint/10226078/1/verscharen_etal26.pdf) review transport in tangled fields. [Xu and Yan](https://arxiv.org/abs/1307.1346) study compressible MHD turbulence and Mach-number dependence. [Pucci et al.](https://arxiv.org/abs/2610.13865) find a rigidity-dependent ratio and low-rigidity flattening for isotropic magnetic turbulence. Here the field orientation statistics are varied at fixed rms and scattering law, with explicit kinetic error bounds for two anisotropic geometries.

Text and data CC BY 4.0. Code Apache-2.0.
