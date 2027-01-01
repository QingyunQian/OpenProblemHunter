# Research log for PC-9643

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I separated achievable optimal decoding from the actual unknown readout, then checked how much baseline calibration forces a behavioral gain. A two-type design and a tunable linear mode illustrate distinct mechanisms. I separated the held-out score test from the replay conditions needed for a causal claim.

## Verification

I checked the multiplier sign against the fixed-score equality and the polygon extrema against the two decision kernels. An exact rational program independently compares the primal and dual endpoints for six baseline and tolerance pairs. I checked the simultaneous penalty on both signed laws and differentiated the finite-latency signal-to-noise ratio using stationary prestimulus variance.

## Scope

The numerical examples are analytic designs. There are no new animal data. The causal interpretation requires a sufficient response and an intervention-compatible decision mechanism. The aggregate-score bound is sharp for the stated information, and can narrow if joint response and choice data are available.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009643/)

- [Is criticality a unified set-point of brain function?](https://pmc.ncbi.nlm.nih.gov/articles/PMC12374783/)
- [Finite integration time can shift optimal sensitivity away from criticality](https://www.nature.com/articles/s42005-026-02584-w)
- [Unique Information Through the Lens of Channel Ordering](https://pmc.ncbi.nlm.nih.gov/articles/PMC11764511/)
- [Arousal-informed neuronal avalanches operate near criticality](https://pmc.ncbi.nlm.nih.gov/articles/PMC13742520/)

## Prior work on this problem

The criticality literature distinguishes state variation from a controlled benefit, and finite-integration analyses already show sensitivity optima away from the transition. Optimal decision rules compare the attainable values of two channels. The new test here asks for a guarantee over unknown, behaviorally calibrated decision rules, with drift tolerances, explicit witnesses for both signs, and a simultaneous uncertainty correction. No earlier Commons solution located.
