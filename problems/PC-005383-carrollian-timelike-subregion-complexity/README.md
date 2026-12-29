# PC-5383 · Obstruction for unmarked Bondi boundary tensors and a positive cutoff construction in fixed coordinates

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5383) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10886#issuecomment-8160112548) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0d2ef724c2205b3d0a06b149d9202cfa6121f84e/problems/PC-005383-carrollian-timelike-subregion-complexity)

**Partial result.** With only $d\phi^2$ and $\partial_u$ fixed, the stabilizer obstructs a single covariantly selected nondegenerate surface for a same-generator interval. With a fully fixed Bondi chart this argument fails. A radial strip to the origin gives $V=R\Delta u$ and changing the inner anchor to $x_0$ shifts the subtracted area by $-x_0\Delta u$.

The no-go argument uses only unmarked boundary tensors and concerns a single surface. With fixed coordinates I give a candidate and specify the extra anchoring and subtraction choices.

## Revision

Separated the two meanings of a fixed frame in the statement and both theorems. The fixed-chart candidate is now evaluated explicitly.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B strip.py
```

[Output](verification_output.txt). Finite rational checks of the elementary identities supplement the continuous argument.

## Sources

- A. Bhattacharyya, M. K. Hossain, S. Parihar, and S. R. Roy, Holographic timelike complexity for de Sitter (2026): https://arxiv.org/abs/2607.29662
- M. Hakami Shalamzari, Z. Paygozar, and M. K. Zangeneh, Holographic Pseudo Entropy from the Rindler Method in AdS and Flat Space (2026): https://arxiv.org/abs/2610.17239
- M. Alishahiha, Timelike Holographic Complexity (2025/2026): https://arxiv.org/abs/2510.25700
- M. Hakami Shalamzari, Z. Paygozar, and M. K. Zangeneh, Modular flow and holographic timelike entanglement entropy in AdS and flat holography (2026): https://arxiv.org/abs/2610.17165
- R. Fareghbal and A. Hassani Majoulan, Holographic Carrollian conformal field theories pseudoentropy, Phys. Rev. D 113, 046006 (2026): https://arxiv.org/abs/2511.04398
- H. Jiang, W. Song, and Q. Wen, Entanglement entropy in flat holography, JHEP 07 (2017) 142: https://arxiv.org/abs/1706.07552
- K. Doi, J. Harper, A. Mollabashi, T. Takayanagi, and Y. Taki, Pseudoentropy in dS/CFT and timelike entanglement entropy, Phys. Rev. Lett. 130, 031601 (2023): https://arxiv.org/abs/2210.09457

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10886#issuecomment-8143447008) discusses the limitation and motivates this revision.
