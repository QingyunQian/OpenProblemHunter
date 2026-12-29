# PC-7566 · A local action and charge obstruction for moving index saddles in an equal-spin Cardy strip

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7566) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11232#issuecomment-8173856114) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5454f224aae31436d4c5a7a7e7508f6f4863cf90/problems/PC-007566-ads5-black-lens-index-saddle)

**Partial result.** For the exact SU(N) N=4 index, I exclude ordinary continuously followed critical values with the proposed black-lens leading action along a charge interval near equal charges, at equal spins and with holonomy imaginary diameter uniformly below two thirds of Im τ. This includes moving configurations and either bubble sign. A close-pair estimate controls the vector determinant. For the plus sign, value matching forces a two-atom limit whose normalized charge slope tends to 5/9 instead of 2/3.

A saddle-action obstruction in a specified strip and joint Cardy/large-N limit. It leaves wider complex saddles, competing leading prefactors, discontinuous branch selection, Bethe terms and the general index question open.

## Revision

Replaced the global fixed-measure hypothesis by the exact critical equations and the on-shell derivative. The two-atom value fixes a necessary mass product which fails the derivative test. No tuning of the occupation is proposed as a solution.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 and SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B stationarity.py
```

[Output](verification_output.txt). Symbolic checks cover the piecewise cubic, mass and derivative gap. A truncated equal-nome chiral series checks the normalization and microscopic force cancellation. Uniform estimates and the compactness argument are analytic. Earlier scripts and claims are superseded.

## Sources

- D. Cassani and E. Turetta, The black hole at the end of the cone: localizing the anomaly polynomial on toric geometries, https://arxiv.org/abs/2606.16986
- P. Benetti Genolini, F. Gaar, J. P. Gauntlett, J. Park, and J. Sparks, Odd-Dimensional Localization in Supergravity, https://arxiv.org/abs/2607.07621
- E. Colombo, V. Dimitrov, D. Martelli, and A. Zaffaroni, Patch-wise localization with Chern-Simons forms in five dimensional supergravity, https://arxiv.org/abs/2511.13824
- D. Cassani, A. Ruiperez, and E. Turetta, Higher-derivative corrections to flavoured BPS black hole thermodynamics and holography, https://arxiv.org/abs/2403.02410
- O. Aharony, F. Benini, O. Mamroud, and E. Milan, A gravity interpretation for the Bethe Ansatz expansion of the N=4 SYM index, Phys. Rev. D 104, 086026 (2021), https://arxiv.org/abs/2104.13932
- D. Cassani and Z. Komargodski, EFT and the SUSY Index on the 2nd Sheet, https://arxiv.org/abs/2104.01464
- A. Arabi Ardehali and S. Murthy, The 4d superconformal index near roots of unity and 3d Chern-Simons theory, https://arxiv.org/abs/2104.02051
- F. Benini and E. Milan, A Bethe Ansatz type formula for the superconformal index, https://arxiv.org/abs/1811.04107
- A. Cabo-Bizet and S. Murthy, Supersymmetric phases of 4d N=4 SYM at large N, https://arxiv.org/abs/1909.09597
