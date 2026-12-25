# PC-4005 · Spin-weighted curvature of multicolor ionization and a phase-switchable molecular spin filter

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Multiphoton Berry-curvature and spin-torque theory of electron spin orientation in chiral molecules](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4005)

**Full solution**. Oriented, four-centre effective molecule, perturbative single-ion channel. One plus two-photon interference. Explicit input state, detector aperture and spin convention.

I use a chiral effective dipole model with three nonorthogonal transition directions and an axial spin-orbit matrix. For balanced reduced fields, high-color polarization proportional to $`e_z+e_x/2`$ and phase $`\pi/2`$, the two oriented mirror forms give $`P_z=12/13,-4/5`$. A half-turn of the first about lab y instead gives $`-12/13`$. The original orthogonal model is an achiral orientation control. Pure opposite spin at a single polarization is insufficient to establish chirality.

This is a fully specified effective molecular Hamiltonian with an idealized s continuum, not ab initio data for a chemical sample. The prediction concerns the selected channel at leading nonzero order with the sum-frequency field scaled quadratically in the weak fields.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
