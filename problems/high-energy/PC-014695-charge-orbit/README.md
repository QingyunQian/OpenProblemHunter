# PC-14695 · Saddle-dominated scrambling of a holographic angular momentum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014695/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A positive quadratic interaction of the three integrated R charges implements a mixed boundary condition for an internal rotation in a controlled AdS dual. In a stationary ensemble of rotated macroscopic half-BPS states, the normalized squared commutator has exponential rate one in a growing time window. The typical rate on the same orbit is zero. This is an existence result with global observables and a nonlocal deformation.

Run `python3 -B verify.py` using Python 3.12 with NumPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Xu, Scaffidi and Cao, Does scrambling equal chaos?](https://arxiv.org/abs/1912.11063) motivates the rare-trajectory mechanism. The upper bound and logarithmic-time transfer for the particular charge observables are supplied here.
* [Lin, Lunin and Maldacena, Bubbling AdS space and 1/2 BPS geometries](https://arxiv.org/abs/hep-th/0409174) gives the droplet dictionary. [Corley, Jevicki and Ramgoolam](https://arxiv.org/abs/hep-th/0111222) give the Schur-state basis.
* [Witten, Multi-trace operators, boundary conditions, and AdS/CFT correspondence](https://arxiv.org/abs/hep-th/0112258) gives the general idea of mixed data. The charge boundary term and its flux check are explicit in the proof.

Text and data CC BY 4.0. Code Apache-2.0.
