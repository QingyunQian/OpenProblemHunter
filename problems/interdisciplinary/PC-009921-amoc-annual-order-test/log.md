# Research log for PC-9921

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The test uses annual AMOC output on the hosing ramp and separate constant-forcing continuations. The annual Gaussian recurrence and the scalar Markov order restriction require different tests. The results are stated for those nulls with explicit scoring windows and are not alarm rates.

## Verification

The null likelihood uses the entire scoring sample but the alternative updates only after prediction. The first third supplies standardization and quantiles. The unrestricted cubic design matrices have full column rank. On the constant-forcing branches the Bernoulli maxima agree between adjacent pooling and the minimum-prefix method. The direct-state observation and constant-forcing restrictions are essential.

## Scope

This is a direct annual-state falsification test on published hosing experiments. Annual averages can themselves hide state. The result leaves latent annual averaging, colored noise, warming-driven generalization and comparative alarm lead times open. These statistics test the stochastic surrogate law rather than the CESM equations or the existence of a fold.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009921/)

- [Huntingford, Ritchie and Clarke](https://npg.copernicus.org/articles/33/385/2026/) for the surrogate and [van Westen, Vanderborght and Dijkstra](https://esd.copernicus.org/articles/16/2063/2025/) for the constant freshwater branches, the quasi-equilibrium experiment and the transition.
- [Archived model output](https://github.com/RenevanWesten/AMOC-Saddle-Node/tree/e063b6ea64edbab18e2c36a8f22eb5309d6b88c0/Data) and the corresponding [analysis code](https://github.com/RenevanWesten/AMOC-Saddle-Node/tree/e063b6ea64edbab18e2c36a8f22eb5309d6b88c0/Program). [Zhang et al.](https://arxiv.org/abs/2509.06450) for a different AMOC warning strategy.
- [Wasserman, Ramdas and Balakrishnan, Universal inference](https://arxiv.org/abs/1912.11436) for likelihood comparisons. The conditional argument and order-constrained maximization are given here.

## Prior work on this problem

The posing study develops the deterministic cubic. The CESM branch study provides annual transport data and stability evidence. The new comparison uses a conditional likelihood bound for all monotone one-step probabilities and a separate assessment of Gaussian cubic regressions on the same records. I found no prior Physics Commons solution on the card.
