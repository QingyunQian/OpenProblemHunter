# PC-90667 · A volume-order commutator bound for Coulomb interactions and pair-channel probes on the sphere

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The fractional quantum Hall gap for real electrons: prove incompressibility at filling 1/3 with the Coulomb interaction](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90667)

**Partial result**. A uniform operator estimate for the physical spherical Coulomb Hamiltonian and the two-body perturbations in milestone 1. It bounds neutral spectral weight and constrains possible gap stability along interpolations.

For any fixed finite combination $`W`$ of pair channels, $`\|\mathrm{ad}_W^k H_C\|\le C_k(Q+1)`$ for every fixed $`k\ge1`$, on the entire fermionic Fock space. In particular a uniform neutral gap forces extensive or smaller variance and fidelity susceptibility in the $`V_3`$ direction. A gap closing criterion follows from the converse inequality.

This is a necessary condition for incompressibility, not a proof of a positive gap. Constants may depend on the fixed set of pair indices and the commutator order. The excitation-energy sum rule below needs no nondegeneracy assumption.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
