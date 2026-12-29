# PC-7138 · Where Elsässer coherence resides and which terms supply it

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007138/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A pair of periodic velocity-forced isothermal MHD runs measures spectral support and signed contributions to residual energy and spectral slope. The direct guide transfer cancels in total energy even where it strongly exchanges residual energy. The measured partition is finite-window and forcing dependent.

Run `python3 -B verify.py` using Python 3.12, NumPy and SciPy on one CPU thread (two short 3D integrations, several minutes). The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Skalidis et al.](https://arxiv.org/abs/2512.11973) report forced weakly compressible residual spectra. [Cho and Lazarian](https://arxiv.org/abs/2612.27571) compare guide-plane forcing and inverse transfer. [Lazarian and Cho](https://arxiv.org/abs/2612.27583) describe velocity condensation. [Skalidis](https://arxiv.org/abs/2607.15347) treats the geometry of second-order Elsässer statistics. The new calculations resolve simultaneous signed transfers and measure the difference between excluding modes from the diagnostic and excluding them from the forcing. For a fast consistency check of the supplied output, run `python3 -B slopes.py`.

Text and data CC BY 4.0. Code Apache-2.0.
