# Work log for PC-10279

The main obstacle was to reproduce nonzero pair marginals within the available unit probability mass. I combined biased phase thresholds with local polar-angle shifts. The countable residual simulation samples a single finite path per trial.

Run `python3 verify.py`. On 4,096 rational subintervals the two shift constraints are certified. The mass ceiling is 0.999202, the pair coefficient is at least 0.475154 and the triple coefficient at least 0.475274 before thinning. The analytic tail accounts for all omitted harmonics.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
