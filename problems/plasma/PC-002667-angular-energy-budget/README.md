# PC-2667 · What angular energy flow could close the PSP–Solar Orbiter radial budget?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002667/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The measured 49% rise would require net inward side flux of 2.63% of the radial energy flux at each edge of a symmetric 10° half-width sector under a stated normalization. A conservative transport and sampling construction reproduces the same radial increase with any lateral share between zero and one. A separate mean-field test bounds the magnetic channel.

Run `python3 -B verify.py` using Python 3 with SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Joint PSP and Solar Orbiter energy study](https://iopscience.iop.org/article/10.3847/1538-4357/aeb3ea), [speed and density profiles](https://content.cld.iop.org/journals/0004-637X/1012/2/195/revision1/apjaeb3eaf1_lr.jpg), [flux profiles](https://content.cld.iop.org/journals/0004-637X/1012/2/195/revision1/apjaeb3eaf3_lr.jpg) and [energy profile](https://content.cld.iop.org/journals/0004-637X/1012/2/195/revision1/apjaeb3eaf4_lr.jpg) give the observed radial budget and reference scales.
* [NASA technical memorandum on prototype-stream transport](https://ntrs.nasa.gov/api/citations/19790019939/downloads/19790019939.pdf), indexed figure-caption excerpt, gives earlier context for meridional energy and mass transport. No numbers from that simulation enter these estimates.

Text and data CC BY 4.0. Code Apache-2.0.
