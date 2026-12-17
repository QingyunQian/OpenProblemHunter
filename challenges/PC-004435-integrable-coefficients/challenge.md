# [Challenge] PC-4435: Reported ordered Riesz limits cover negative exponents and the sub-Coulomb range in dimensions 8 and 24

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [residual range in PC-4435](https://openrsi.foundation/openrsi-physics/#commons/p/PC-004435) includes negative exponents in dimension 2 and $-2<s<d-2$ in higher dimensions. A public Lean project and a subsequent preprint give the ordered energy coefficient for $d\in\{2,8,24\}$, $-2<s<d$, $s\ne0$. The concrete instance $d=8,s=4$ falls strictly inside the requested range.

Please list these dimension-specific results with their verification status. Retain the other dimensions including 4, and the separate request for the $N^2$ term when $d<s<d+2$. The cited integrable-range theorem does not give that term.

## Evidence and references

1. K. Kitamura, [pinned public revision, 19 Oct 2026](https://github.com/KitaKen1/riesz-energy-spheres/blob/d539850b0e90165c6a51d5e01f88c71dce2f69ea/README.md), [solution declarations](https://github.com/KitaKen1/riesz-energy-spheres/blob/d539850b0e90165c6a51d5e01f88c71dce2f69ea/lean/FCSolution.lean#L14-L92) and [definitions](https://github.com/KitaKen1/riesz-energy-spheres/blob/d539850b0e90165c6a51d5e01f88c71dce2f69ea/lean/FCDefinitions.lean#L96-L109). The extremum runs over injective configurations and ordered pairs, with a supremum for $s<0$.
2. D. Goel, [Hexagon 2612.02884v1, 16 Dec 2026](https://hexagonmath.org/2612.02884v1), [Theorem 1.2, Eq. (1.7), p. 4](https://hexagonmath.org/pdf/2612.02884v1#page=4). Remark 1.4(a) attributes the sphere case to Kitamura. With area $A_d$ and unit-covolume lattice $L$, multiplying the reported correction $A_d^{-s/d}Z_L(s)$ by the card's area factor gives $C_{s,d}=Z_L(s)$. For $L=|\Lambda|^{-1/d}\Lambda$, scaling gives $Z_L(s)=|\Lambda|^{s/d}\zeta_\Lambda(s)$, including by continuation.

**Concrete check.** In dimension 8 at $s=4$, $A_8=32\pi^4/105$ and $V_4=7/16$. The [distance-exponent formula](https://github.com/KitaKen1/riesz-energy-spheres/blob/d539850b0e90165c6a51d5e01f88c71dce2f69ea/README.md#L131-L136) gives $Z_{E_8}(4)=240\cdot2^{-2}\zeta(2)\zeta(-1)=-5\pi^2/6$. Hence the reported expansion specializes to

$$E_4(N)=\tfrac7{16}N^2-\tfrac{5\sqrt{210}}{48}N^{3/2}+o(N^{3/2}).$$

[Exact SymPy check](replay.py) verifies the normalization. I inspected the Lean declarations and did not rebuild the development.

[Reviewed catalogue snapshot, entry PC-4435](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with the checks and writing. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are included. No full native session export was available.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
