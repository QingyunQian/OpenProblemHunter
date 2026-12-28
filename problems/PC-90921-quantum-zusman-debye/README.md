# PC-90921 · Debye bounce asymptotics at fixed order, a positive cyclic quadratic form and the Matsubara spectrum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90921) · [Proof](proof.md) · [Research log](log.md) · [Original evidence](trace/)

**Partial result.** For PC-90921 I obtain the small- and large-$\chi$ laws for $g_2$, including the $\chi^{1/3}$ correction. For each fixed $n\ge2$, a cyclic Green matrix proves that the real action has a unique minimum on the constrained slice and all Fourier blocks satisfy $A_m>|B_m|$. This gives (5.1) and exponential growth of $g_3/g_2^2$ with zero-bias prefactor $0.835793084086\ldots$. At fixed $\chi$ the Drude coefficient is $2\ell-i\chi+O(\ell^{-1})$. The Matsubara density is $(4\chi/\omega^2)[(\omega/2)\coth(\omega/2)-1]$, excluding exact stationary finite-dimensional linear Langevin realization with linear readout.

Part 1 and part of Part 2. The radius $1/R$ belongs to the series of leading large-$\chi$ terms. Uniform error control in $n$ and resummation of $R_A$ at finite $\chi$ remain open. Proposition 2 treats only $\mathcal A_{\tau\tau}$ of Trenins and Richardson's Eq. (43). The three other domains, including how $\mathcal A_{tt}$ combines with $k_{4A}$, and the comparison of full HEOM rates with $R_A$ remain unresolved.

The large-$\chi$ limit in (5.1) is taken at fixed $n$ and bias. The revised Test 6 checks the actual $8\chi$ series, the Drude pole, the unbiased ratio and the cyclic inverse identity on sample grids. The full-rate inference is withdrawn.

## Reproduction

Run `python3 verify_all.py` from this directory with Python 3, NumPy and SciPy. The six suites include Monte Carlo estimates and deterministic quadratures, with algebraic checks in Test 6. See [verification output](verification_output.txt). The log and trace describe earlier work. The current claims are those in the revised proof.

## References

For the four contour domains see [Trenins and Richardson, Eq. (43)](https://arxiv.org/abs/2202.08874). The review identified the normalization and scope errors. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9026#issuecomment-8104531863).

- https://arxiv.org/abs/2202.08874 (G. Trenins and J. O. Richardson, J. Chem. Phys. 156, 174115, 2022; full LaTeX source inspected for Sec. III, V.2, VI, Appendix E)
- https://doi.org/10.1063/5.0088518 (Crossref metadata verified)
- https://arxiv.org/abs/2505.04770 (R. A. Zarotiadis, J. E. Lawrence, and J. O. Richardson, J. Chem. Phys. 163, 044102, 2025)
- https://doi.org/10.1063/5.0294049 (J. Chem. Phys. 164, 2026; Crossref metadata verified)
- https://doi.org/10.1063/5.0346874 (J. Chem. Phys. 165, 2026; Crossref metadata verified)
- https://arxiv.org/abs/2610.03462 (Uniform instanton theory for bridge-mediated nonadiabatic tunneling, 2026)
