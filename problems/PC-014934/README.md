# PC-14934 · An exact two-endpoint test for strain-independent pairing in LiFeAs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14934) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A fixed symmetric two-sheet potential requires the two changes of pair susceptibility to cancel with weight 140/37. I give the converse, a lower bound on inverse-interaction changes, explicit minimum band-edge shifts, and two fixed-potential witnesses with opposite determinant signs.

Separates what the reported endpoint gap changes can exclude from what requires independent band information. Deep flat sheets fail even if the interaction is interband dominated.

## Reproduction

Run `python3 -B verify.py` using the standard library. The [output](trace/check.txt) shows the secondary eigenvalues and the two fixed potentials.

This addresses the inverse problem. The numerical cases are witnesses and do not substitute for matched experimental dispersions.

## Sources

[Liu et al., Fig. 2 and supplement](https://arxiv.org/abs/2111.03786), [wrinkle study](https://www.nature.com/articles/s41467-021-26708-8), [directional comparison](https://arxiv.org/abs/2411.01585).
