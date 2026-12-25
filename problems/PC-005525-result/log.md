## Research record

I use the physical-design quadratic relaxation setting of 2410.20375 and 2208.04411, with related photonic bounds in 2504.10469. The extra constraints share a matrix-valued first design moment across every filtered equation. I found no previous solution on the card.

The strict test uses an explicitly specified small scalar reaction-diffusion element problem. The mesh analysis gives worst-case resources, with no assertion of a uniform improvement on every refined mesh or a performance claim about a particular waveguide.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

## Revision 2026-12-25T12:16:49+00:00

[Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/6983#issuecomment-8056545362)

Corrected the attaining point to $`(32/31,-4/31)`$. The new primal certificate shows why the entire earlier quadratic family stops at $`1/61`$, and the joint vertex constraint removes that witness.

The original export describes the submitted version. The changes above were developed with Codex (GPT-6). The current proof and check supersede the corresponding files in that export. See the [earlier files](https://github.com/QingyunQian/OpenProblemHunter/tree/0943cd857738544089d7dff920269c90e84e3578/problems/PC-005525-result).

## Follow-up theorem

The separation extends to every symmetric two-mode filter with contrast $`0<\gamma<1`$ under the stated spectral assumptions. For odd stiffness $`\lambda\ge2`$ the three optimal values are $`1/\lambda^2`$, $`\gamma^2/(\lambda^2-1+\gamma^2)`$ and $`\gamma^2/(\lambda^2+\gamma^2)`$. For arbitrary dimension a separate subdivision theorem gives a computable $`O(h^2)`$ bound on the relaxation error and recovers a feasible design from every cell lift. This assumes a uniform inverse bound and the number of cells can grow exponentially with dimension.

[Follow-up operations, source, and test outputs](trace/extension.jsonl). This dated supplement records work with Codex (GPT-6) on the additional result. The earlier material remains available at its [previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/dcebe10c86bf7fef2dfcb87c5c6c55bd6c6635ce/problems/PC-005525-result).
