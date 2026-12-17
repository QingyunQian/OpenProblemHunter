# [Challenge] PC-715: Restrict the signed four-fifths relation to its inertial-range regime

The [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000715) introduces increments for $\ell>0$ at $\nu>0$ and writes the signed third-order law as an equality in that definition. Its own source restricts the relation to the inertial range. The later order of limits for the exponents does not qualify the earlier displayed equality.

Please describe the signed moment as obeying the four-fifths law in an appropriate inertial-range limit, with the required averaging and forcing assumptions. Keep $S_p$ as the absolute structure function. This clarification does not determine the absolute exponents or require changing the numerical score.

## Evidence

Let $M_3=\mathbb E|u(x)\cdot e|^3<\infty$. Homogeneity and $|a-b|^3\le4(|a|^3+|b|^3)$ imply

$$
|\mathbb E[(\delta_\ell u)^3]|\le\mathbb E|\delta_\ell u|^3\le 8M_3.
$$

The magnitude $4\epsilon\ell/5$ exceeds this for $\ell>10M_3/\epsilon$. At the other end, whenever the longitudinal derivative has a finite third absolute moment, Jensen's inequality along the segment bounds the absolute third moment by $\ell^3\mathbb E|\partial_e u_e|^3$. This second observation is conditional on regularity.

- [Sreenivasan and Yakhot, 2 June 2021, p. 5](https://arxiv.org/pdf/2106.01293#page=5), cited by this card, explicitly place this relation in the inertial range.
- [Bedrossian et al., 26 March 2018](https://arxiv.org/abs/1803.09695) specify an averaged version in a suitable inertial range with additional hypotheses.
- [The update to #972](https://github.com/OpenRSI-Foundation/physics-commons/issues/972#issuecomment-7735878335) concerns the scored lags and exponent selection. This report concerns the physical statement alone.

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

OpenAI Codex assisted with source comparison, checks and writing. The activity log is a selected reconstruction. Text and data under CC BY 4.0.
