# DSSYK fixed-clock probabilities, the bare-geodesic obstruction and an exact weighted static-patch match

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** At fixed saddle the forward clock change preserves every chord probability. The opposite sign of the linear Hamiltonian on the same real preparation conjugates the amplitudes. The full metric has a different lapse. For the positive root $H_+$, $\langle2|H_+|0\rangle=-1/16+O(h)$ with $h=|\log q|$. Only the rescaled entry for $hH_+$ is of order $h$. Bare boosted geodesics and the specified JT linear weight miss the finite-time curve. An explicit function of the normalized dilaton in (5.20) reproduces it exactly on the pole-anchored branch.

The fixed-clock identity transports the linear semiclassical result of Heller et al. The Abel data determine the increasing branch only. A microscopic derivation selecting a particular weight, a unique observer theory and convergence for nonlinear chord expectations remain open.

I withdraw the general exclusion of dilaton weights and the nonlinear limit previously asserted in (2.23). Sections 2.2–2.4 distinguish time orientation, preparation, clock and normalization. The positive root in the numerical comparison has reversed orientation and a different preparation. Its data are diagnostic only.

[Revised derivation](proof.md) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11158#issuecomment-8148553526) · [Earlier record](trace/)

## Reproduction

Run `python3 verify_all.py` with NumPy and SciPy. See [captured output](verification_output.txt). The log and trajectory describe the original version. The revised proof and conventions above supersede their claims.
