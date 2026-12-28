# Research log for PC-3496

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3496) to define the target. I address the actual logistic binary channel. The information bounds use a dyadic mixed-block code and conditional field innovations. The mode calculation uses a finite-frequency Gaussian comparison with a Bayes-risk limit. I keep the random constant mode specified by the covariance.

The calculation produced the following result. With D the on-site variance, D ∼ (log L)/(2π), the information is of order 1+K/√D in a square and K√((1+log(L/√K))/D) in scattered design expectation. No Fourier component is half resolved on a subextensive square. For scattered sites at K ∼ c log L, the limiting posterior/prior ratio for mode p is (1+4c/(1+4π²|p|²))⁻¹. I also obtain a uniform no-Zipf regime.

The sharp large-sample growth of the resolved-mode count, equality thresholds and rank tails outside the proved regimes remain open. Scattered designs are revealed.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The sharp large-sample growth of the resolved-mode count, equality thresholds and rank tails outside the proved regimes remain open. Scattered designs are revealed.
