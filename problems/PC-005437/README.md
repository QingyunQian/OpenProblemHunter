# PC-5437 · Free-energy conditioning cancels the high-sector common covariance at the odd-p saddle

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5437) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

**Partial result.** For odd p ≥ 3 under the stated Gaussian saddle and extremal-state conditioning, the breakpoint correction equals G₃. The high-sector triple becomes (G₁ − G₃, 0, 0), numerically (0.36252, 0, 0) in the cubic example. The low-sector redraw still uses a collision moment.

Conditional saddle result for odd p. The high-sector correction is symbolic and numerical. A proof of convergence of the conditioned Gibbs measures is open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10576#issuecomment-8124478055) suggested the breakpoint correction and pointed to [Subag and Zeitouni](https://arxiv.org/abs/1509.03098) for extremal critical values.

## Reproduction

Run `python3 identity.py` with SymPy and `python3 condition.py` with SciPy for the [corrected high sector](condition.txt). The original simulation program prints a fixed-m diagnostic before conditioning.

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3, NumPy, SciPy and a C++17 compiler.

## References

[Equilibrium fluctuations in mean-field disordered models](https://arxiv.org/abs/2202.07560).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10576#issuecomment-8124478055) · [Revised argument](proof.md)
