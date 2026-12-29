# Convergent weak-field off-forward tensor in the subthreshold strip and certified backscattering from a localized magnet

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-5736](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5736) · **partial result**

For a real Schwartz magnetic field localized in all three spatial directions with weak Fourier $L^1$ norm $\|v\|_1 = \eta < 1 - |\operatorname{Im} K_4|/2$, I obtain the renormalized off-forward spinor-loop polarization tensor obeying both Ward identities as convergent weak-field quadratures inside the subthreshold strip $|\operatorname{Im} K_4| < 2$. In the normalization $\eta^2\|h\|_2^2/(16\pi^2)$ of the proof, the on-shell backscattering element at photon energy $m/4$ has central value $-30237089122149263/44992639437845299200 \approx -0.000672045239$ and lies strictly inside $[-0.000672056, -0.000672035]$ (exact enclosure $[-0.000672055181, -0.000672035297]$), including certified error bounds for simplex truncation, momentum smearing, and every higher background order.

**Scope and open parts.** The explicit convergent quadratures and error bounds apply to the weak-field amplitude expansion ($\|v\|_1 < 1 - |\operatorname{Im} K_4|/2$) inside the Euclidean and subthreshold complex-energy strip $|\operatorname{Im} K_4| < 2$, with no gradient truncation. Frequencies outside this strip (including above the pair-production threshold $|\omega| \ge 2m$) are only outlined via physical-sheet analytic continuation, and strong-field nonperturbative regimes remain open.

[Proof](proof.md) · [Original research record](trace/session.jsonl) · [Revision-1 trajectory](trace/revision_1_trajectory_redacted.jsonl) · [Checks](log.md)

## Sources

- [Fedotov et al.](https://arxiv.org/abs/2203.00019), [Ilderton and Kingham](https://arxiv.org/abs/2409.01372) and [Marmier et al.](https://arxiv.org/abs/2411.08162) for the question and earlier regimes.
- [Gies and Roessler](https://arxiv.org/abs/1107.0286) for worldline numerics in inhomogeneous magnetic fields.
- [Earlier slab proposal, #12939](https://github.com/OpenRSI-Foundation/physics-commons/issues/12939) for comparison.

Text and data CC BY 4.0. Code Apache-2.0.
