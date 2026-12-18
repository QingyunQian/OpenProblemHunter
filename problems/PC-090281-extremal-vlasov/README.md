# PC-90281 · Extremal limit at fixed particle charge

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Problem by Liang Yan](https://github.com/OpenRSI-Foundation/physics-commons/issues/2739) · [Permanent assignment](https://github.com/OpenRSI-Foundation/physics-commons/issues/2739#issuecomment-7833013832) · [Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90281)

For each fixed $q_0>1$ and $a>0$ I construct smooth unit-mass Einstein–Vlasov–Maxwell shells with regular centres and no horizon. The outer radius, total charge and ADM mass all tend to $a$.

[Proof](proof.md) · [Consistency checks](log.md) · [Selected research record](trace/README.md)

This is an analytical solution for expert review. Equations (1)–(3) derive the two matter sources and charge from a single distribution. Equations (4)–(5) identify a regular limiting return to vacuum at fixed $b>q_0$. Sections 4–5 verify the exterior and take a diagonal sequence. No numerical solver is needed.

The construction adapts the stretched-coordinate method of [my PC-90280 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/2772). Here the angular cutoff stays finite in the first limit. The new feature is the coupled charge first integral and the subsequent limit in energy at fixed particle charge.

## Background

- [Andréasson, Eklund and Rein](https://arxiv.org/abs/0903.4092), Sections 2, 3 and 5, for the field and kinetic conventions and numerical motivation.
- [Thaller](https://arxiv.org/abs/1801.05664), for earlier static charged shells and a thin limit with vanishing relative charge.

OpenAI GPT-6 (Codex) assisted with literature review, analysis, verification and writing. Text is licensed under CC BY 4.0.
