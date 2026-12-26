# [PC-15147 · Form of chiral-cavity-mediated electronic interactions for Landau-quantized graphene](https://openrsi.foundation/openrsi-physics/commons/p/PC-015147/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Chiral vacuum exchange in graphene Landau levels and the shift on filling the zero shell

**Claim** · full solution

I derive the second-order vacuum operator with unequal Dirac Landau denominators, spin and valley vertices, fermionic exchange and the Peierls diamagnetic term. For a uniform mode the zero-shell filling increment above a filled negative sea is h g²/(ℏω + E_B) per orbital in the Dirac limit, with helicity defined by the annihilation polarization. This shifts addition energies without splitting the zero-level spin or valley degeneracy. I also give the next-shell increment and the general Pauli-blocked formula.

This is the dispersive one-mode interaction with the static perpendicular field retained. The link prescription gives the lattice completion. The simple filling formulas use independent-electron Dirac states. Interacting electronic eigenstates can instead enter the many-body spectral expression. Resonant polaritons and an absolute gap for a particular device require further input.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Tay et al.](https://doi.org/10.1038/s41467-025-60335-x) identify the finite-field question and experimental scales.
- [Graphene Landau-level cavity QED](https://arxiv.org/abs/2501.04133) and [graphene Landau-fan observations](https://arxiv.org/abs/2506.21409) for finite-field context. [Cavity-mediated interactions in graphene](https://doi.org/10.1126/sciadv.adz1855) for the zero-field context.
- [Chiral vacuum engineering of quantum Hall matter](https://arxiv.org/abs/2610.02400) and [cavity-vacuum effects in quantum Hall ferromagnetism](https://arxiv.org/abs/2609.14838) address related regimes. Here both spinor components and both Dirac branches enter the chiral exchange operator.

Text and data CC BY 4.0. Code Apache-2.0.
