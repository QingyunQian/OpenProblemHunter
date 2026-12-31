# PC-8616 · A positive-flux family with pressure-to-advection ratio tending to one fifth

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Pressure contribution to the squared-speed correlation at large spatial dimension](https://openrsi.foundation/openrsi-physics/commons/p/PC-008616/)

**Full solution**

Pressure need not be subleading under the stated ensemble and scale assumptions. I construct smooth stationary homogeneous isotropic Navier–Stokes ensembles with variance one per component, forcing supported at vanishing wavenumbers, and forward kinetic energy flux tending to one across an expanding band. At every fixed nonzero separation the two divergences have ratio $1/5+o(1)$ even though $\|p\|_2/\||v|^2\|_2\to0$. This tests the general large-scale stochastic forcing formulation.

The forcing is colored, non-Gaussian and dimension-dependent. The examples have a structured invariant subspace and nonlocal transfer. They disprove a universal deduction from the stated statistical and scale assumptions. They do not determine the ratio for Gaussian white pumping, dynamically selected chaotic states or a prescribed local cascade.

## Reproduction

From submission/ run `python3 verify.py` with the Python standard library. The proof in [the solution](submission/solution.md) includes the uniform estimates. The finite checks give the two rational Fourier tables and an independent truncated recurrence diagnostic.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008616/)

G. Falkovich, I. Fouxon and Y. Oz, [New relations for correlation functions in Navier–Stokes turbulence](https://arxiv.org/abs/0909.3404), especially the discussion of (15) and (21)–(22) in the preprint. Their argument motivates the comparison of the two divergences.

A. Alexakis and L. Biferale, [Cascades and transitions in turbulent flows](https://arxiv.org/pdf/1808.06186), discussion of two-dimensional three-component flows. The out-of-plane velocity acting as a transported scalar is standard. The matched family, finite pressure moments and scale estimates below are the proposed construction.
