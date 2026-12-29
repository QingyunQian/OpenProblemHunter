# PC-14709 · A local-drift heating curve for dark photons in a clumpy IGM

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014709/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Conditional on the sustained three-dimensional heating law, a mass-conserving evolving lognormal model gives mixing limits of 5.75, 2.39 and 2.92 in units of 10⁻¹² at masses 0.9, 2 and 3.2 in units of 10⁻¹³ eV. The prescription counts actual local crossings, applies temporal and spatial coherence cuts and exhibits substantial sensitivity to the size of a coherently driven region.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Li et al., Eqs. (14)–(16)](https://arxiv.org/html/2611.40902v1) and [PDF](https://arxiv.org/pdf/2611.40902) supply the conditional sustained heating law. [Hook et al.](https://arxiv.org/pdf/2510.13956) address the nonlinear saturation alternative. [Witte et al.](https://arxiv.org/abs/2003.13698) discuss structure in earlier dark-photon constraints.

Text and data CC BY 4.0. Code Apache-2.0.
