# PC-91541 · Vanishing Hall pump for injective PEPS with controlled blocking maps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do finite-range frustration-free lattice models always have zero Hall conductance? (conjecture of Bachmann, Du and Fraas)](https://openrsi.foundation/openrsi-physics/commons/p/PC-091541/)

**Partial result**

The pump of Eq. (11) is $O(L^{-\infty})$ for gapped spin families with a unique ground state represented by injective PEPS after bounded blocking with polynomially bounded condition numbers. This includes fixed injective tensors, allows disorder, and requires no gap at other fluxes. A more general sufficient criterion with commuting, possibly non-Hermitian virtual charge insertions works also for the normalized trace at bounded ground degeneracy.

This proves the interacting-class milestone. The paper gives a noncommuting spin family with a direct full-space gap proof. The general frustration-free conjecture, including arbitrary unique ground states, remains open.

## Reproduction

Read [solution.md](submission/solution.md). From submission/ run `python3 verify.py` with SymPy. It tests the virtual charge identities with a non-Hermitian insertion on a triangle and the scalar perturbation bounds. The gap proof and the thermodynamic estimate are analytic.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091541/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5251)

[Problem and milestones](https://github.com/OpenRSI-Foundation/physics-commons/issues/5251). [Bachmann, Du and Fraas](https://arxiv.org/abs/2610.21172) for the free-fermion context. [Zhang, Levin and Bachmann](https://arxiv.org/pdf/2107.10316), Fig. 2 and (8)–(11), for the strings and pump prescription. [Nachtergaele and Sims](https://arxiv.org/pdf/math-ph/0506030) for Lieb–Robinson locality. [PEPS symmetry and canonical forms](https://arxiv.org/pdf/0908.1674) for background on virtual symmetries. The charge decomposition used here is derived in the text.
