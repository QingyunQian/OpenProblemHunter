# PC-12222 · A directed geodesic principle for coalescing potential Burgers maps in every dimension

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12222) · full solution

For potential Burgers with a $C^{1,1}$ initial potential on any flat torus, a single directed map action gives free kinetic motion on smooth intervals and the smallest-enclosing-ball velocity at every shock, including degenerate multiple mergers. It has a unique calibrated minimizer from any Lipschitz start map, including collapsed maps. Its segments are length minimizing.

The whole stated potential Burgers construction benchmark. The semigroup consists of Lipschitz label maps with a clock. Subtract half the squared enclosing radius computed from the initial Hopf–Lax envelope. The proof gives a quantitative label-space stability bound and recovers the minimizing trajectories from continuous upper approximations to the shock correction.

This is time-directed geometry depending on the initial potential. It supplies the requested model for further extensions, without asserting a fixed Riemannian metric or a selection rule for rotational shocks in general compressible systems.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Geometric Hydrodynamics in Open Problems, `3.1](https://arxiv.org/pdf/2205.01143), [Khanin and Sobolevski](https://arxiv.org/pdf/1211.7084) for the trajectory law, [Cannarsa, Cheng, Hong and Wang, Appendix A](https://arxiv.org/pdf/2409.00961) for the related single-curve maximal-slope construction.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
