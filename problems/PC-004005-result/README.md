# PC-4005 · Spin-weighted curvature of multicolor ionization and a phase-switchable molecular spin filter

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Multiphoton Berry-curvature and spin-torque theory of electron spin orientation in chiral molecules](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4005)

**Full solution**. Oriented, four-centre effective molecule, perturbative single-ion channel. One plus two-photon interference. Explicit input state, detector aperture and spin convention.

A helicity-odd contraction on two Cartesian slots of the color amplitudes yields the spin torque. For the specified model the conditional polarization is $`P_z=\chi\sin(2\theta)\sin\phi`$ and $`P_x=P_y=0`$. The enantiomers can give opposite pure spin outputs from an unpolarized doublet. Perfect contrast requires equal coherent path strengths.

This is a fully specified effective molecular Hamiltonian with an idealized s continuum, not ab initio data for a chemical sample. The prediction concerns the selected channel at leading nonzero order with the sum-frequency field scaled quadratically in the weak fields.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
