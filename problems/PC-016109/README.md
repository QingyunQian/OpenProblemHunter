# PC-16109 · A classically evaluatable pure family whose preparation would put EXP in PP/poly

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16109) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Assuming EXP is not contained in PP/poly, I construct an explicit classically evaluatable family of nonnegative pure states with no uniform quantum preparation under any polynomial-length injective representation. In fact a nonuniform preparation family at a specified inverse-polynomial infidelity suffices for the collapse.

This answers the classically evaluatable alternative under a worst-case language assumption. A code hides a multilinear evaluation state on all supports up to a linear fraction of the qubits. To recover worst-case input values despite approximation errors I fix a polynomial list of interpolation lines before postselection.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Conditional solution to the stated disjunction. The explicit complexity assumption is unproved. The separate combination of efficient global sampling and amplitude access is left open.

## Sources

[Weggemans thesis](https://ir.cwi.nl/pub/35738/PhD_thesis_Weggemans.pdf), [synthesis with an NP oracle](https://arxiv.org/abs/2611.02370) and [Aaronson on PostBQP](https://arxiv.org/abs/quant-ph/0412187).

## Original Codex session

[Read the problem-specific export](trace/session-export.md) · [Download JSONL](trace/session-export.jsonl)

The record includes the original construction notes, the change to fixed directions before postselection, the full proof-writing call and the analytic checks. The result remains conditional on EXP lying outside PP/poly. The record preserves event order. Where the app supplied no event time, the export gives the nearest recorded clock markers.
