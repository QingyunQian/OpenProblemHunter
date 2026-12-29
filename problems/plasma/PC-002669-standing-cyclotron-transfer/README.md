# PC-2669 · Coherent work on the resonance flanks and reversal at the cyclotron line centre

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002669/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Both effects occur. The coherent linear response already produces losses on one flank and in one velocity half-space. At the actual resonant speed the linear response gains on both sides. Full orbits at the published amplitude reverse one of those gains, and removing the wave magnetic force removes that reversal.

Run `python3 -B verify.py` using Python 3, NumPy, SciPy and g++ with C++17 on Linux. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Original article, Sec. V, Figs. 6 and 13, Appendix B](https://arxiv.org/pdf/2507.19436) supplies the setup and the reported pattern. All numerical responses here were recomputed independently.

Text and data CC BY 4.0. Code Apache-2.0.
