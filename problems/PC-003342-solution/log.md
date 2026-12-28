# PC-3342 · Method and checks

I checked the original slope conventions and matched experimental series before comparing mechanisms. A temperature-dependent population and a diffusion process both offer ways to vary amplitude without a large change of slope. The finite-domain diffusion model also yields the two distinct temperature laws with static barrier populations, so I used this simpler microscopic implementation. I tested finite walk eigenvectors, exact rate sums and their intermediate asymptote. An exploratory ratio check caught a missing factor two in the one-sided asymptotic normalization. The final calculation keeps both odd-mode spacing and the one-sided factor.

I tested the effect of the low-rate cutoff in the activated regime, compared three sizes and rates and calibrated the temperature examples to published fit scales. I also checked what density a specified dipole would require, estimated moving-kernel corrections and varied the dielectric contribution. The trace records exploratory choices as well as the final calculation.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/8221689d80323e7e17af4b0d4ad60a16c801efc7/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

## Revision

I credited the earlier spectral and perpendicular distance law and the experimental comparison. I worked out the parallel geometry in Fourier space, tested its two-point prediction by Bessel quadrature, and quantified when the finite walk leaves the measured frequency band. I removed the fitted temperature model and identified the unsupported barrier and kinetic assumptions. The filter comparison remains conditional.

[Review response](revision.md)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9795#issuecomment-8118809356). A mechanism for robustness is that both measurement bands stay between the lowest and highest relevant diffusion rates while milling changes the active population or contrast. Neither microscopic identification nor the temperature dependence follows. The experimental pairs need separate technical-noise controls.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
