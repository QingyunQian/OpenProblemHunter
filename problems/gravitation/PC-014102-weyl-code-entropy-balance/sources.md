# Scope, sources and checks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Cao and Carroll, sections IV and V](https://arxiv.org/abs/1712.02803) connect integrated area and matter responses with the projected gravitational equation. [Cao, sections 3.3 and 4.1](https://arxiv.org/abs/2112.00199) formulates the equilibrium condition and the missing Lorentz requirement. The task addressed here is their combination for a restricted free-field model at first order.

[Cao, Cheng, Karthikeyan, Li and Preskill](https://arxiv.org/abs/2603.13475) analyze state-dependent geometries in approximate codes using optimal recovery and a residual proto-area. Here the decoder is specified and the geometric entropy is measured on separate link registers. The sign and value of its derivative follow from the isometry. No optimal-recovery claim is made.

[Peschel](https://arxiv.org/abs/cond-mat/0212631) gives the free-fermion correlation-matrix description. The half-space boost law is the standard Bisognano–Wichmann result. See the [discussion of the Rindler modular Hamiltonian](https://arxiv.org/abs/1702.00412) and the [Cauchy-data formulation for the Weyl field](https://pmc.ncbi.nlm.nih.gov/articles/PMC11882735/). Section 4 evaluates the relevant particle-hole matrix element directly. The half-space law itself and the linearized Einstein identities are prior theory.

The contribution is the simultaneous finite-cut isometry with a controlled recovery bound, the weighted-logarithm passage to continuum responses under finite-dimensional boosted dynamics, and their combination with a common-metric plane-integral check. The model selects a free dynamics, uses large link dimensions and tests integrated planes. No full emergent local theory of gravity is claimed.

Run `python3 verify.py` with the Python standard library. One CPU thread returned PASS for five direct entropy derivatives, 16 spinor pairs, five Fourier multipliers and a tilted translated plane. The test evaluates entropy from actual finite Schmidt amplitudes for a single link, compares the overlap formulas pointwise, checks the multiplier by quadrature and tests the translated phase. It does not infer continuum convergence from numerical data.

OpenAI Codex (GPT-6) assisted with research, derivation, drafting and checks.
