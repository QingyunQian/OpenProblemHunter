# PC-7566 · Two-site stationary splittings at ratio 2/3 and a fixed-distribution obstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7566) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11232#issuecomment-8161014387) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-007566-ads5-black-lens-index-saddle)

**Partial result.** The two-cluster example in the review invalidates the earlier exclusion. I extend it to a potential-dependent fraction over a neighborhood. Conversely, one fixed measure matching on the entire negative simplex cannot even satisfy positional stationarity at the center.

Real holonomies in the leading equal-spin potential only. The fate of individual contributions to the index remains open.

## Revision

Withdrew the global no-contribution claim and the local-to-global Fourier inference. The corrected result distinguishes moving masses from fixed distributions.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B splits.py
```

[Output](verification_output.txt). Exact tests cover the potential, derivative, curvature and both unequal fractions.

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
