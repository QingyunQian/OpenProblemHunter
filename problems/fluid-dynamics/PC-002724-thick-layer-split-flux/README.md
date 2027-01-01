# PC-2724 · A thick periodic layer with simultaneous inverse and forward flux plateaux

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Absence of inverse energy cascade at ultra-large horizontal scales in thick fluid layers](https://openrsi.foundation/openrsi-physics/commons/p/PC-002724/)

**Partial result**

For a structured steady solution, not stationary turbulence, the signed criterion is attainable. I obtain $\Pi(K)/\varepsilon\to-1/2$ throughout the specified low-wavenumber interval and $+1/2$ on an expanding high-wavenumber interval. Stirring occupies a shrinking relative shell of vertically varying modes. The inverse transfer is entirely a direct interaction of two forcing-scale modes with the drag-scale mode. Its sign need not suppress the inverse flux.

The example is a stationary random translate of a structured exact solution, invariant along one oblique direction. It supports nonlocal fluxes and has no claim to be a mixing attractor. A negative flux plateau alone does not imply a local inverse cascade. Selection by generic incoherent stirring and locality would be further hypotheses.

## Reproduction

See [solution](submission/solution.md) for the infinite-chain limit. In submission/ run Python 3 on verify.py to check lattice constraints, the truncated forced balance and both flux signs.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002724/)

A. Alexakis, [Quasi-two-dimensional Turbulence](https://arxiv.org/abs/2411.08633), for the thick-layer question and split transfers. The advected velocity construction is related to the forward-transfer block in [PC-8616, §3](https://github.com/QingyunQian/OpenProblemHunter/blob/7292c2e9e1be9dd30f87aebbccc503889f160fde/problems/fluid-dynamics/PC-008616-pressure-flux-counterexample/submission/solution.md). Here the zero vertical mode is a sink. The forcing moves to the two sidebands, and a new balance between the odd and even Fourier subsequences fixes the flux split.
