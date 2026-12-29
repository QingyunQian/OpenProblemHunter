# PC-5106 · An entropy crossover and a normalization obstruction in a boundary proxy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5106) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11006#issuecomment-8173851777) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5454f224aae31436d4c5a7a7e7508f6f4863cf90/problems/PC-005106-dgkt-designer-gravity-boundary-penrose)

**Partial result.** At fixed energy the leading homogeneous Gross–Neveu proxy has entropy gain precisely above unit absolute cubic coupling. Matching the quadratic and thermal coefficients and the signed deformation gives a crossover below 4/5 for one active sector. This rules out that calibration as an explanation of the known pair of bulk tests.

Partial boundary-model test in alternate quantization. The former λ=f/s_c identification was assumed. A free spectator extension can fit both tests only in a derived interval. The microscopic bulk interpretation remains open.

## Revision

Defined the operator, field normalization, energy coefficients and signed cubic deformation. The single-sector mismatch is now independent of the disputed critical input.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify_all.py
```

[Output](verification_output.txt). The discrete thermal calculation tests λ=0, .8, 1 and 1.1 and checks the large-amplitude scaling and the two normalizations. No numerical soliton coefficient is used.

## Sources

- N. Engelhardt and R. Nally, Cosmic Censorship in the Landscape of SUSY-Broken AdS Vacua, https://arxiv.org/abs/2611.21722
- O. DeWolfe, A. Giryavets, S. Kachru, and W. Taylor, Type IIA Moduli Stabilization, JHEP 07 (2005) 066, https://arxiv.org/abs/hep-th/0505160
- P. Narayan and S. P. Trivedi, On The Stability Of Non-Supersymmetric AdS Vacua, JHEP 07 (2010) 089, https://arxiv.org/abs/1002.4498
- F. Marchesano, J. Quirant, and M. Zatti, New instabilities for non-supersymmetric AdS_4 orientifold vacua, JHEP 10 (2022) 026, https://arxiv.org/abs/2207.14285
- F. Apers, M. Montero, T. Van Riet, and T. Wrase, Comments on classical AdS flux vacua with scale separation, JHEP 05 (2022) 167, https://arxiv.org/abs/2202.00682
- F. Apers, J. P. Conlon, S. Ning, and F. Revello, Integer Conformal Dimensions for Type IIA Flux Vacua, Phys. Rev. D 105 (2022) 106029, https://arxiv.org/abs/2202.09330
- I. R. Klebanov and E. Witten, AdS/CFT Correspondence and Symmetry Breaking, Nucl. Phys. B 556 (1999) 89-114, https://arxiv.org/abs/hep-th/9905104
- E. Witten, Multi-Trace Operators, Boundary Conditions, And AdS/CFT Correspondence, https://arxiv.org/abs/hep-th/0112258
- T. Hertog and G. T. Horowitz, Designer Gravity and Field Theory Effective Potentials, Phys. Rev. Lett. 94 (2005) 221301, https://arxiv.org/abs/hep-th/0412169
- M. Henneaux, C. Martinez, R. Troncoso, and J. Zanelli, Asymptotic behavior and Hamiltonian analysis of anti-de Sitter gravity coupled to scalar fields, Annals Phys. 322 (2007) 824-848, https://arxiv.org/abs/hep-th/0603185
- A. J. Amsel and D. Marolf, Energy Bounds in Designer Gravity, Phys. Rev. D 74 (2006) 064006, https://arxiv.org/abs/hep-th/0605101
- A. J. Amsel, T. Hertog, S. Hollands, and D. Marolf, A tale of two superpotentials: Stability and Instability in Designer Gravity, Phys. Rev. D 75 (2007) 084008, https://arxiv.org/abs/hep-th/0701038
- T. Faulkner, G. T. Horowitz, and M. M. Roberts, New stability results for Einstein scalar gravity, Class. Quant. Grav. 27 (2010) 205007, https://arxiv.org/abs/1006.2387
- N. Engelhardt and A. C. Wall, Coarse Graining Holographic Black Holes, JHEP 05 (2019) 160, https://arxiv.org/abs/1806.01281
- N. Engelhardt and G. T. Horowitz, A Holographic Argument for the Penrose Inequality in AdS, Phys. Rev. D 99 (2019) 126009, https://arxiv.org/abs/1903.00555
- A. Folkestad, The Penrose Inequality as a Constraint on the Low Energy Limit of Quantum Gravity, Phys. Rev. Lett. 130 (2023) 121501, https://arxiv.org/abs/2209.00013
- A. Folkestad, Holographic Time Crystals vs Penrose, JHEP 03 (2026) 203, https://arxiv.org/abs/2502.01723
