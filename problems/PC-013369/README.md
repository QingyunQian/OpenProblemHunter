# PC-13369 · Finite boxworld simulation of all bipartite process correlations and a sharp GYNI bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13369) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Yes. For quantum output dimensions $d_A,d_B$, primed box output alphabets of sizes $d_A^2,d_B^2$ suffice. The local operations are deterministic. I also obtain a linear feasibility criterion for the observed correlations and the sharp binary GYNI probability $D/(D+1)$ when both primed output cardinalities are bounded above by $D\ge2$ and the other internal sizes are unrestricted.

Whole question. Tag each CP outcome with a unitary error basis and use its difference from the primed output to conjugate the quantum output. Summing tags gives a fixed depolarizing channel. Mixed differences vanish by channel normalization and the local wires cancel the conjugations termwise. Separately, an affine decomposition with three entrywise domination constraints gives an exact observable test. The sharp score implies a nonclosed union over finite internal sizes.

## Reproduction

Run `python3 verify.py` and compare [the output](trace/check.txt). All entries share integer denominators. Python 3 with the standard library suffices.

The proof addresses correlations for given finite instruments. It does not claim a universal local embedding of quantum theory. The tests are exact finite examples supplementary to the dimension-independent argument.

## Sources

[Bavaresco et al., arXiv:2411.00951](https://arxiv.org/pdf/2411.00951), Eqs. (33), (A87)–(A93), Appendix A.6 and (B3)–(B6) for the definition and existing decomposition. The common cardinality cap in the new score bound differs from fixing the smaller output alphabet.

## Original Codex session

[Read the problem-specific export](trace/session-export.md) · [Download JSONL](trace/session-export.jsonl)

The export includes the source lookups, the finite-label construction and GYNI prediction, the proof draft, and the check of 4,096 tensor entries and seven GYNI cases. The record preserves event order. Where the app supplied no event time, the export gives the nearest recorded clock markers.
