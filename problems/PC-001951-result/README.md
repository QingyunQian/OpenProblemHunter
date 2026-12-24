# PC-1951 · Two-mode guide length halving with passive dispersive tensors and uniform port bounds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Propagation-length compression in multimode waveguides and waveguide arrays](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1951)

**Full solution**. Constructive branch for a straight integrated rectangular guide section with both abrupt interfaces included and a declared 0.2 percent full bandwidth.

A half-length anisotropic insert reproduces two unequal modal delays up to 0.05 radians of relative phase error throughout the band, with power transmission above 0.99999 and zero mode conversion in the ideal structure.

An effective-medium Maxwell design with ideal conducting walls and a transparent frequency interval. It needs artificial magnetic dispersion. No claim of a specific fabricated optical metamaterial or arbitrary bandwidth is made.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
