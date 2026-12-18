# PC-90278 · The relaxed catenoidal pull has one nondegenerate minimum

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90278) · [Proposal #2700](https://github.com/OpenRSI-Foundation/physics-commons/issues/2700) · [Full proof](proof.md) · [Research log](log.md) · [Timestamped research events](trace/README.md)

**Proposed full solution.** For every fixed $0\le m<1$, the minimum half energy per radian gives a pull $P_m(a)$ with exactly one stationary point $a_m\in(0,\sqrt3)$. The pull decreases strictly before that point and increases strictly afterwards, with $P_m''(a_m)>0$.

## Review guide

The proof is analytic and requires no external computations. The [original materials](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/a9f23120558bd9f63fdd04ce7b53797bc056f9a4/neckpull) by Xinglang Zhang and Zhiqing Cui establish the profile and the endpoint signs. Section 1 recalls the ingredients used.

1. In §2 check (3)–(6). The radius response divided by the conformal slope is strictly concave as a function of conformal position. The sign of the derivative reduces to an integral against a factor with at most one change of sign.
2. In §3 check the differential inequality at a hypothetical critical point of $-v''/v'$. The small-coordinate estimate (9) uses $a^2\le3$.
3. In §4 compare the two responses and the ratio of the two weights. To obtain strict nondegeneracy, take the difference quotient on a fixed compact interval to one side of the sign change.
4. For $a\ge\sqrt3$, §5 compares the weight to $\operatorname{sech}^3 t$ and the response to $3\tanh(t)/5$. The reference integral vanishes exactly. Section 6 proves existence using the small-radius divergence.

The statement is for the prescribed catenoid with full profile relaxation in the question. There is no assertion at $m=1$ or about the mechanics of a constrained closed vesicle. The argument has not been independently refereed.

Research and drafting used OpenAI GPT-6 via Codex. Original text and data CC BY 4.0.
