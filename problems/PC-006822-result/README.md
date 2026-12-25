# PC-6822 · Cycle-integrated self four-force of a prescribed periodic two-lobe current

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Desingularized integral-equation modeling of relativistic electromagnetic radiation reaction on deformable finite-size particles](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6822)

**Partial result**. Partial result for a period-integrated electromagnetic self-force with a fixed outer boundary in the mean rest frame. A time-resolved retarded force balanced against radiation and changing field momentum remains open.

The dimensionless mean outgoing power and axial momentum are about 1.268815 and 0.552818 for the specified polarization profiles. These numbers are independent of the uniform static charge density. They persist even at arbitrarily small internal speeds as that density is raised. The laboratory impulse is obtained by a Lorentz transformation. There is no inferred dependence on a relativistically moving outer boundary.

Only the cycle impulse is computed. The prescribed current requires external work and stresses. A time-resolved balance must retain bound-field momentum.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
