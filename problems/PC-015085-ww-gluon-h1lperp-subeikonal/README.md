# PC-15085 · A longitudinal moment criterion for the separated symmetric WW contribution

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15085) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11295#issuecomment-8162271480) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-015085-ww-gluon-h1lperp-subeikonal)

**Partial result.** The symmetric imaginary first moment vanishes at separated transverse positions. After subtracting the zero-frequency numerator, a finite absolute first longitudinal moment excludes a constant term. A two-sided C/z² tail would instead give −πC in the stated normalization.

This establishes the regular Fourier-limit criterion and an analytic borderline example. Whether the renormalized QCD correlator satisfies it, including possible rapidity dependence and contact terms, remains open.

## Revision

Corrected the cyclic trace argument and withdrew the criticism of Kovchegov and Li, the old diagram claim and the incomplete spectator calculation.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B tail.py
```

[Output](verification_output.txt). Checks the even borderline Fourier integral against a sine-integral expression and compares a fixed longitudinal cutoff.

## Sources

- Y. V. Kovchegov and M. Li, Weizsäcker–Williams Gluon Helicity Distribution and Inclusive Dijet Production in Longitudinally Polarized Electron–Proton Collisions (2025): https://arxiv.org/abs/2504.12979
- P. Caucal and F. Salazar, Transverse momentum dependent parton distributions at small x (2026): https://arxiv.org/abs/2610.26004
- M. Li, Quasi-Classical Evaluation of Gluon Saturation Induced Helicity Effects (2024): https://arxiv.org/abs/2411.13431
- P. J. Mulders and J. Rodrigues, Transverse momentum dependence in gluon distribution and fragmentation functions, Phys. Rev. D 63, 094021 (2001): https://arxiv.org/abs/hep-ph/0009343
- S. Meißner, A. Metz, and K. Goeke, Relations between generalized and transverse momentum dependent parton distributions, Phys. Rev. D 76, 034002 (2007): https://arxiv.org/abs/hep-ph/0703176
- D. Boer, S. Cotogno, T. van Daal, P. J. Mulders, A. Signori, and Y.-J. Zhou, Gluon and Wilson loop TMDs for hadrons of spin <= 1, JHEP 10 (2016) 013: https://arxiv.org/abs/1607.01654
- H. Liu, X. Xie, and Z. Lu, Gluon TMDs from J/psi production in longitudinally polarized deeply inelastic scattering (2023): https://arxiv.org/abs/2310.00609
