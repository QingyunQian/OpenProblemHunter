# [PC-13088 · A structural reduction for layered qubit UPBs and a dual square-trade test](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13088)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Joining a tight UPB layer to a complete basis layer to preserve tightness is already known from Augusiak et al. (arXiv:1112.3238, Sec. V.2, Method 1, Eq. (42)) via Pironio's observer-lifting theorem (quant-ph/0503179, Theorem 4), with their examples $`\mathcal{U}_4`$ (tight) and $`\mathcal{U}_{10}`$ (not tight) giving the one-outer-site Shifts cases. Beyond those prior results, the layer reduction here proves exact equality of tight-face codimensions even when the inner face is not a facet (for complete multi-site outer coverage with one incomplete layer and shared ambient settings) and gives general non-facet criteria whenever the outer list is incomplete or two or more layers are incomplete. In general, the hole-coloring and square-trade rules are an exact dual reformulation of the per-basis dimension test, with an explicit Hadamard integer coloring bound; the three- and five-site Shifts checks reproduce known cases from Example 5 of arXiv:1205.3076.

The general coloring formulation has an unknown per uncovered vertex before contraction and is not the requested general structural classification. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Qubit UPB construction (Sec. V.2, Method 1, Eq. 42; $`\mathcal{U}_4, \mathcal{U}_{10}`$) https://arxiv.org/abs/1112.3238

Lifting Bell inequalities, Pironio (Theorem 4) https://arxiv.org/abs/quant-ph/0503179

Generalized Shifts, Example 5 https://arxiv.org/abs/1205.3076

Text and data CC BY 4.0. Code Apache-2.0.
