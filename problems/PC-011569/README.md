# PC-11569 · First coefficient versus first period of phonon scattering in eight 3D networks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11569) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

The initial scattered displacement coefficient is the projected Hessian acting on the incident velocity. For localized static responses spread over many modes, degree-matched power ratios range from 0.93–1.21 initially but 1.77–2.48 after one period in eight three-dimensional samples.

Compares a static local compliance criterion to exact time evolution with two sizes, a matched control, a small-time error bound and modal overlap diagnostics.

## Reproduction

Use `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. Read the [table](trace/check.txt) in adjacent all-site and matched pairs after omega.

The finite amorphous networks demonstrate time dependence. The data do not establish a Rayleigh exponent or identify nonlinear cores in the source glass.

## Sources

[Time-resolved protocol](https://arxiv.org/abs/2401.08918), [comparison of low-mode indicators](https://arxiv.org/abs/2504.15878), [two-dimensional comparison](https://arxiv.org/abs/2505.04026).
