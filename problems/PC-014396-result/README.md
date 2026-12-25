# PC-14396 · An orbital crossing at matched static screening in a model of local gate resonators

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Equilibrium phase shifts from graphite gate plasmons in van der Waals devices](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14396)

**Partial result**. Possibility result in an idealized dimer array with one lossless lumped oscillator per cell and a prescribed ferromagnetic Ising exchange. Determining the correlated electronic phase in a graphite-gated device remains open.

Changing only the mode inertia changes the ground-state orbital preference at fixed static kernel. The boundary $`h_c=[e(t_+)-e(t_-)]/2`$ is a one-cell crossing independent of $`J`$. The exchange favors uniformity. Disjoint all-level bounds imply opposite signs of orbital polarization at the same bias, stable to bounded intercell perturbations of sufficiently small norm per cell. A fixed number of local resonators gives a vanishing energy density shift.

An effective circuit and electronic model with ideal lossless patterned gates. The construction predicts a possibility and a discriminant, without assigning the parameters to a measured material or treating gate losses.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
