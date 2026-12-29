# PC-3236 · When random-barrier fluidity and a half-power loss flank overlap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003236/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The exact mechanical identities, a same-isotherm test on 551 paired squalane shear points, and the corrected RBM prediction give a finite overlap for compliance loss. The modulus-loss result differs. A spectral criterion specifies when a reversible jump process gives the same frequency dependence for strain and tagged displacement.

Use `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. The input files are [measured shear points](shear.csv) and [published fit parameters](fit.csv). [The extractor](extract.py) regenerates both via `python3 -B extract.py data.pdf repeat_shear.csv repeat_fit.csv` with Poppler pdftocairo 24.02.0. Its input is the squalane PDF below, SHA-256 `9cf4faff64097f23afcf3bd20aa26a9cf5ad4a6002b4a68ac47e0f65d91aef2e`. Digits beyond plot precision facilitate reproduction. Original measurements and published fits are due to the cited authors.

## Sources and scope

- [Hecksher, Olsen and Dyre, supercooled squalane](https://arxiv.org/pdf/1701.05086), Figs. 5a,b and 7 and Eq. (11). Source of the plotted shear measurements and the secondary-process sensitivity test.
- [Schrøder, Dyre and Scalliet, Dynamics of viscous liquids and the Random Barrier Model](https://arxiv.org/pdf/2603.09027), discussion of inherent dynamics and the two RBM approximations near Eq. (6).
- [Schrøder and Dyre, Solid-like mean-square displacement in glass-forming liquids](https://jcdyre.dk/2020_JCP_152_141101.pdf), the modified binary liquid and discussion of displacement versus fluidity.

Text and data CC BY 4.0. Code Apache-2.0.
