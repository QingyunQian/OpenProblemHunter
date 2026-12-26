# PC-3342 · Method and checks

I checked the original slope conventions and matched experimental series before comparing mechanisms. A temperature-dependent population and a diffusion process both offer ways to vary amplitude without a large change of slope. The finite-domain diffusion model also yields the two distinct temperature laws with static barrier populations, so I used this simpler microscopic implementation. I tested finite walk eigenvectors, exact rate sums and their intermediate asymptote. An exploratory ratio check caught a missing factor two in the one-sided asymptotic normalization. The final calculation keeps both odd-mode spacing and the one-sided factor.

I tested the effect of the low-rate cutoff in the activated regime, compared three sizes and rates and calibrated the temperature examples to published fit scales. I also checked what density a specified dipole would require, estimated moving-kernel corrections and varied the dielectric contribution. The trace records exploratory choices as well as the final calculation.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/8221689d80323e7e17af4b0d4ad60a16c801efc7/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
