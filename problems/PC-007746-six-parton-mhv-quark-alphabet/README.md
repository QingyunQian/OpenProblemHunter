# PC-7746 · Two orientation sheets in the triple-collinear alphabet test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7746) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11389#issuecomment-8162543716) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/6bd5c46a757d456a483dae71b7cbdda8c7b67a0c/problems/PC-007746-six-parton-mhv-quark-alphabet)

**Partial result.** The squared normalized pseudoscalar is fixed by the invariant ratios and fractions, yet its two signs remain distinct under proper rotations. A rational family shows that the missing odd structure need not vanish at leading order.

This repairs the boundary-condition analysis only. It leaves the 137-letter sufficiency question open, including reconstruction of the genuine symbol constraint matrices.

## Revision

Withdrew the unsupported Module 6 results and the claimed six-gluon check. Replaced the parity exclusion with an explicit two-sheet obstruction and a conditional linear test.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B orientation.py
```

[Output](verification_output.txt). Exact null momenta, centroid, Gram determinant and opposite orientations at identical scalar data.

## Sources

- S. Carrôlo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, "QCD Scattering Amplitudes and Prescriptive Unitarity" (2026): https://arxiv.org/abs/2602.02783
- S. Carrôlo, D. Chicherin, J. M. Henn, Q. Yang, and Y. Zhang, "Bootstrapping two-loop six-gluon amplitudes in QCD" (2026): https://arxiv.org/abs/2606.27801
- J. M. Henn, A. Matijašić, J. Miczajka, T. Peraro, Y. Xu, and Y. Zhang, "Complete function space for planar two-loop six-particle scattering amplitudes" (2025): https://arxiv.org/abs/2501.01847
- S. Abreu, J. Dormans, F. Febres Cordero, H. Ita, B. Page, and V. Sotnikov, "Analytic Form of the Planar Two-Loop Five-Parton Scattering Amplitudes in QCD" (2019): https://arxiv.org/abs/1904.00945
