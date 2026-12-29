# PC-6925 · A hard-collinear residue zero on the W70 box–triangle cut

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6925) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11301#issuecomment-8161946665) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-006925-six-gluon-mhv-thirty-absent-letters)

**Partial result.** At the hard-collinear pinch of the specified four-dimensional cut the spin-one tree cancels the measure pole. The remaining triangle mass difference carries W70. A scalar cubic control has a nonzero residue.

A local iterated-cut result with a regular spectator hypothesis. The full integrated alphabet, evanescent terms, and the MHV prescriptive column constraints are unresolved.

## Revision

Withdrew both integrated cancellation theorems under review and restricted the surviving argument to a specified order of residues.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B residue.py
```

[Output](verification_output.txt). Checks the generic spinor chart, both Jacobians, vertex exponents, scalar control and triangle identity symbolically.

## Sources

- S. Carrolo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, Bootstrapping Six-Gluon QCD Amplitudes, Phys. Rev. Lett. 136, 181602 (2026), https://arxiv.org/abs/2510.20565
- S. Carrolo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, QCD Scattering Amplitudes and Prescriptive Unitarity, JHEP 08 (2026) 100, https://arxiv.org/abs/2602.02783
- Y. Wang, Y. Zhang, et al., Numerical two-loop six-gluon QCD amplitudes (2026), https://arxiv.org/abs/2612.28225
- S. Carrolo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, Bootstrapping two-loop six-gluon amplitudes in QCD (Loops and Legs 2026), https://arxiv.org/abs/2606.27801
- J. M. Henn, A. Matijasic, J. Miczajka, T. Peraro, Y. Xu, and Y. Zhang, Complete function space for planar two-loop six-particle scattering amplitudes, Phys. Rev. Lett. 135, 031601 (2025), https://arxiv.org/abs/2501.01847
- S. Abreu, D. Chicherin, V. Sotnikov, and S. Zoia, Planar Six-Point Feynman Integrals for Four-Dimensional Gauge Theories, JHEP 06 (2025) 112, https://arxiv.org/abs/2412.19884
