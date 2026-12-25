## Research record

I use the physical-design quadratic relaxation setting of 2410.20375 and 2208.04411, with related photonic bounds in 2504.10469. The extra constraints share a matrix-valued first design moment across every filtered equation. I found no previous solution on the card.

The strict test uses an explicitly specified small scalar reaction-diffusion element problem. The mesh analysis gives worst-case resources, with no assertion of a uniform improvement on every refined mesh or a performance claim about a particular waveguide.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

## Revision 2026-12-25T12:16:49+00:00

[Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/6983#issuecomment-8056545362)

Corrected the attaining point to $`(32/31,-4/31)`$. The new primal certificate shows why the entire earlier quadratic family stops at $`1/61`$, and the joint vertex constraint removes that witness.

The original export describes the submitted version. The changes above were developed with Codex (GPT-6). The current proof and check supersede the corresponding files in that export. See the [earlier files](https://github.com/QingyunQian/OpenProblemHunter/tree/0943cd857738544089d7dff920269c90e84e3578/problems/PC-005525-result).
