# PC-16105 · Exponential low-band suppression for coherent stabilizer and tensor-network hybrids

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16105) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A single bounded-degree commuting projector sum has exponentially small low-energy weight for every coherent combination of stabilizer × low-cut-rank atoms with subexponential coefficient budget. The site split and tensor ordering may vary by atom. The estimate survives sublinear many extra bounded-arity gates.

This proves a strong spectral-weight statement for the restricted families in the entry point, simultaneously and with hybrids. The full classically evaluatable conjecture remains open.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

The ground state is locally evaluatable by Pauli conjugation. This gives an explicit obstruction to generalizing this construction itself.

## Sources

[Guidable local Hamiltonians](https://arxiv.org/abs/2302.11578) and [prior low-energy stabilizer obstruction](https://arxiv.org/abs/2302.14755). The graph input uses the standard constant-degree expander existence theorem.
