# PC-9921 · A one-state ordering test on the CESM overturning branches and a cubic forecast test on the ramp

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Early-warning skill of a noise-driven tipping-hysteresis surrogate calibrated to an Earth system model](https://openrsi.foundation/openrsi-physics/commons/p/PC-009921/)

**Partial result**

At 0.465 Sv of held freshwater forcing the CESM annual transport record gives log e-value 17.25 against all time-homogeneous one-state models with nondecreasing one-year threshold forecasts, including directly observed scalar white-noise cubic diffusions. The pre-collapse hosing ramp gives 40.93 against an unrestricted Gaussian cubic one-step response with linear forcing. The tests give the null the best fit even on the scored data.

This is a direct annual-state falsification test on published hosing experiments. Annual averages can themselves hide state. The result leaves latent annual averaging, colored noise, warming-driven generalization and comparative alarm lead times open. These statistics test the stochastic surrogate law rather than the CESM equations or the existence of a fold.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The submission combines a statistical argument with published observations or model output. The verification notes include a reproducible [independent check](annual.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009921/)

- [Huntingford, Ritchie and Clarke](https://npg.copernicus.org/articles/33/385/2026/) for the surrogate and [van Westen, Vanderborght and Dijkstra](https://esd.copernicus.org/articles/16/2063/2025/) for the constant freshwater branches, the quasi-equilibrium experiment and the transition.
- [Archived model output](https://github.com/RenevanWesten/AMOC-Saddle-Node/tree/e063b6ea64edbab18e2c36a8f22eb5309d6b88c0/Data) and the corresponding [analysis code](https://github.com/RenevanWesten/AMOC-Saddle-Node/tree/e063b6ea64edbab18e2c36a8f22eb5309d6b88c0/Program). [Zhang et al.](https://arxiv.org/abs/2509.06450) for a different AMOC warning strategy.
- [Wasserman, Ramdas and Balakrishnan, Universal inference](https://arxiv.org/abs/1912.11436) for likelihood comparisons. The conditional argument and order-constrained maximization are given here.

## Prior work on this problem

The posing study develops the deterministic cubic. The CESM branch study provides annual transport data and stability evidence. The new comparison uses a conditional likelihood bound for all monotone one-step probabilities and a separate assessment of Gaussian cubic regressions on the same records. I found no prior Physics Commons solution on the card.
