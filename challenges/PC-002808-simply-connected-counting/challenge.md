# [Challenge] PC-2808: The known cases omit the strict Dirichlet bound on bounded simply connected planar domains

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [PC-2808 record](https://openrsi.foundation/openrsi-physics/#commons/p/PC-002808) lists tilings, products, balls, annuli and box partitions. A preprint covers **every bounded simply connected planar domain** at every energy, without smoothness or a partition assumption. Please add the result with its preprint status and retain the general finite-measure conjecture. The new class includes, for instance, interiors of simple nonconvex polygons without a tiling hypothesis.

## Evidence and references

* Q. Tang and Z. Wang, [arXiv:2610.13139, 9 Oct 2026](https://arxiv.org/abs/2610.13139), [Theorem 1.2, Eqs. (1.2)–(1.3)](https://arxiv.org/html/2610.13139v1). For the Dirichlet eigenvalues counted with multiplicity, $|\Omega|E_j>4\pi j$ for all $j\ge1$.
* R. Speciel, [Hexagon 2612.01172v1, 11 Dec 2026](https://hexagonmath.org/2612.01172v1), [Theorem 1, p. 1](https://hexagonmath.org/pdf/2612.01172v1#page=1), gives a shorter argument for the same result. The sources are related.

**Translation to PC-2808.** For $\mu>0$ let $m=\#\{j:E_j<\mu\}$. If $m>0$, then $4\pi m<|\Omega|E_m<|\Omega|\mu$. For $m=0$ the claim is immediate, and at $\mu=0$ both sides vanish. The factor $(2\pi)^{-2}|B_1|=1/(4\pi)$ is exactly the requested one. No change of boundary condition or convention at a multiple eigenvalue is needed.

The weak counting inequality also passes to a finite-area simply connected planar domain by exhaustion. Take increasing images of concentric subdisks under a Riemann map onto the domain. Each image is bounded and simply connected. Any finite-dimensional trial space with maximal Rayleigh quotient strictly below $\mu$ can be approximated in $H_0^1$ by one with compactly supported basis, still strictly below $\mu$. A sufficiently large image contains these supports. Apply the bounded result there and use the area bound. This extension concerns the weak inequality only.

[Reviewed catalogue snapshot, entry PC-2808](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with the checks and writing. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are included. No full native session export was available.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
