# PC-13793 · When does pion conversion dominate the high-energy axion tail?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013793/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For a specified seven-second SFHo-s18.8 window the reference pion channel yields 9.78 × 10⁵³ escaping particles and 3.37 × 10⁵⁰ erg. A sharp transport calculation separates uncertain occupation and spectral hardening. The tail can remain pion-dominated after the integrated cooling becomes bremsstrahlung-dominated.

Run `python3 -B verify.py` using Python 3.12 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[SFHo-s18.8 integrated spectra, Supplement B](https://arxiv.org/pdf/2512.04185), [potential estimates and uncertainty, pp. 24–25](https://arxiv.org/pdf/2603.18167), [Fore and Reddy, momentum-dependent dispersion, Eq. 20](https://arxiv.org/pdf/1911.02632), [population parameter, Eq. 2.1](https://arxiv.org/pdf/2502.19476), [coupling dependence, Fig. 4](https://arxiv.org/pdf/2607.12025).

Text and data CC BY 4.0. Code Apache-2.0.
