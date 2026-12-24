# PC-14184 · A velocity-edge loss criterion for excluding a maximal scrambling sector

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do sharp fermionic quasiparticles rule out a maximal Gu–Kitaev scrambling front?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14184)

**Full solution**. Additional-condition branch. I give an exact convex-branch test and a sufficient condition directly on the gain and loss parts of a symmetrizable quasiparticle ladder, including a continuous Fermi surface.

If the gain compressed to a fixed thin cap of fastest velocities is strictly dominated by loss in units of the quasiparticle width, then $`|p_s|<|p_1|`$ at low temperature. Uniformly compact rescaled gain with no atom of fastest velocities suffices. A two-velocity example exhibits the reverse ordering with equally sharp rails when uniformity fails.

The reverse-order example is at the effective ladder level. I do not assert that its vertices arise in a particular unitary microscopic metal. The theorem identifies additional sufficient information and does not classify all microscopic models using the one-particle spectrum.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
