# PC-1951 · Narrow-band relative phase matching in an ideal half-length anisotropic guide

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Propagation-length compression in multimode waveguides and waveguide arrays](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1951)

**Partial result**. An ideal lossless effective-medium calculation between perfect conducting walls. An integrated realization with verified dispersion, insertion loss and conversion tolerances remains open.

TE10 and TE01 phases match exactly at the center. Across $`0.999\le x\le1.001`$ the insert meets the 0.05 rad relative-phase tolerance, with ideal transmission above 0.99999 and no mode conversion. The sampled error reaches 0.00808 rad, larger than the reference drift 0.00525 rad. The differential group delays are $`13.258/\omega_0`$ in the insert and $`5.237/\omega_0`$ in the reference.

An effective-medium Maxwell design with ideal conducting walls and a transparent frequency interval. It needs artificial magnetic dispersion. No claim of a specific fabricated optical metamaterial or arbitrary bandwidth is made.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
