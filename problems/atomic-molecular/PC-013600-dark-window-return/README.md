# PC-13600 · Two return kernels for chopped bosons and weakly illuminated fermionic NaK

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013600/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Public research record](log.md)

The bosonic null results bound a truncated dark-return law in a kinetic model. They allow coherent van der Waals returns at the statistical short-range time. The continuous fermionic experiment tests a different transform. In a reanalysis of ten levitated-box points, energy-resolved incoherent p-wave returns with ballistic escape give 45% loss at nominal weak light in the specified 0.5 µK model. An additional removal rate around 12000 per second brings it to 93% and fits the scan. A longer lifetime or enhanced background photoexcitation also fits. The measurements cannot identify a unique microscopic lifetime or dark channel.

The derived bounds state the kinetic assumptions. The box fit uses Fig. 4(c) and profiled normalization, with systematic variations. Its extra rate is an effective requirement in that model. Chopped coherent scattering is taken from the published calculation.

Run `python3 -B verify.py` with NumPy and SciPy.

## Sources

- [Gersema et al.](https://arxiv.org/pdf/2103.00510), Figs. 2–4 and discussion.
- [Bause et al.](https://arxiv.org/pdf/2103.00889), Sec. IV, Fig. 4 and Appendices B–E.
- [Jóźwiak and Karman](https://arxiv.org/pdf/2610.41075), Table I and Figs. 2–4.

Text CC BY 4.0. Code Apache-2.0.
