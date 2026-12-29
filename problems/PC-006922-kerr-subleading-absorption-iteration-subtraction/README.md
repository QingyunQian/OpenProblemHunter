# PC-6922 · First orbital correction to aligned Kerr heating in a prescribed recoil model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6922) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11413#issuecomment-8163308326) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-006922-kerr-subleading-absorption-iteration-subtraction)

**Partial result.** Integrating the leading aligned-spin tidal rates on the perturbed Schwarzschild orbit reduces the next recoil mass and spin coefficients to three explicit moment derivatives. A separate turning-point quadrature checks them at four momenta.

This is a conditional recoil contribution only, given the displayed local rates. Generic spin, complete matching, a closed probe expression and the loop weighting question remain open.

## Revision

Credited the even sector to Eq. (88), withdrew the generic-spin and Magnusian claims, and retained a reproducible conditional recoil derivation.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy, SciPy and NumPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B recoil.py
```

[Output](verification_output.txt). Symbolic polynomial identities and direct turning-point quadrature for p = 0.4, 1, 2, 5.

## Sources

- Y. F. Bautista, Y.-T. Huang, and J.-W. Kim, "Absorptive Effects in Black Hole Scattering", Phys. Rev. D 111, 084020 (2025): https://arxiv.org/abs/2411.03382
- N. E. J. Bjerrum-Bohr, G. Chen, K. Papadimos, N. Shah, and C. Su, "The Effective Kerr-Compton Tree Amplitude from Black Hole Perturbation Theory" (2026): https://arxiv.org/abs/2610.40101
- Y. F. Bautista, M. Driesse, K. Haddad, and G. U. Jakobsen, "A Kerr-black-hole worldline action to O(G^5)" (2026): https://arxiv.org/abs/2611.31377
- R. Aoude, P. Marinellis, and A. Ochirov, "Superradiance from Scattering Amplitudes" (2026): https://arxiv.org/abs/2612.29257
- K. Aoki, T. Sano, and T. Tanaka, "On-shell Approach to Absorptive and Superradiant Scattering of Kerr Black Holes" (2026): https://arxiv.org/abs/2612.34497
- M. V. S. Saketh, Z. Zhou, and M. M. Ivanov, "Dynamical Tidal Response of Kerr Black Holes from Scattering Amplitudes", Phys. Rev. D 109, 064058 (2024): https://arxiv.org/abs/2307.10391
- M. V. S. Saketh, J. Steinhoff, J. Vines, and A. Buonanno, "Modeling horizon absorption in spinning binary black holes using effective worldline theory", Phys. Rev. D 107, 084006 (2023): https://arxiv.org/abs/2212.13095
- A. Cipriani, F. Fucito, C. Heissenberg, J. F. Morales, and R. Russo, "'Waveforms' at the Horizon" (2026): https://arxiv.org/abs/2602.05766
- C. R. T. Jones and M. S. Ruf, "Absorptive Effects and Classical Black Hole Scattering", JHEP 03 (2024) 015: https://arxiv.org/abs/2310.00069
- W. D. Goldberger, J. Li, and I. Z. Rothstein, "Non-conservative effects on Spinning Black Holes from World-Line Effective Field Theory", JHEP 06 (2021) 053: https://arxiv.org/abs/2012.14869
