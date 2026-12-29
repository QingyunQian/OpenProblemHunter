# Work log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

On 2026-12-29 we compared the single-transition proof of [Qian and Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4330), [Shi's earlier exclusion](https://github.com/OpenRSI-Foundation/physics-commons/issues/11537) and the other submissions to the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3562). We retained the high-region comparison and tested a new estimate for the lower region of the process.

The first certificate uses one supporting line for the equal-tail comparison. The refined certificate keeps the variance of the three light masses and uses four applications of Jensen's inequality. The proof documents the adjustment to the Taylor integral in the earlier source. The last step shifts mass in the syndrome law and uses containment of a prescribed letter at each other site of the chosen stabilizer. It improves the penalty without changing the schedule.

OpenAI Codex (GPT-6, default session settings) and GPT-6.3 Astra (xhigh) assisted with the derivations, writing and tests. Remote CPU runs used Python 3.12.3. The [reproduction note](certificate.md) lists the upstream programs and the limits of our replay.
