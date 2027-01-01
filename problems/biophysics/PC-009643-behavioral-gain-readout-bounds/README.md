# PC-9643 · Sharp behavioral gain bounds for neural response changes with an unknown readout

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[When do neural response gains near criticality improve behavior?](https://openrsi.foundation/openrsi-physics/commons/p/PC-009643/)

**Partial result**

I give the exact interval of behavioral gains compatible with the stimulus-conditional response distributions and a baseline score, allowing bounded changes of the animal's decision rule. In a constructed task, neural sensitivity, sign reliability and optimal decoding all improve, yet unchanged readouts at 60% baseline accuracy give changes from −5 to +13 percentage points. A finite-latency mode calculation separates a gain-limited from a fluctuation-limited regime.

The numerical examples are analytic designs. There are no new animal data. The causal interpretation requires a sufficient response and an intervention-compatible decision mechanism. The aggregate-score bound is sharp for the stated information, and can narrow if joint response and choice data are available.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](check_readout.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009643/)

- [Is criticality a unified set-point of brain function?](https://pmc.ncbi.nlm.nih.gov/articles/PMC12374783/)
- [Finite integration time can shift optimal sensitivity away from criticality](https://www.nature.com/articles/s42005-026-02584-w)
- [Unique Information Through the Lens of Channel Ordering](https://pmc.ncbi.nlm.nih.gov/articles/PMC11764511/)
- [Arousal-informed neuronal avalanches operate near criticality](https://pmc.ncbi.nlm.nih.gov/articles/PMC13742520/)

## Prior work on this problem

The criticality literature distinguishes state variation from a controlled benefit, and finite-integration analyses already show sensitivity optima away from the transition. Optimal decision rules compare the attainable values of two channels. The new test here asks for a guarantee over unknown, behaviorally calibrated decision rules, with drift tolerances, explicit witnesses for both signs, and a simultaneous uncertainty correction. No earlier Commons solution located.
