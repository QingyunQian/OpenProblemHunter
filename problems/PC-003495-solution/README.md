# [PC-3495 · Shared information scaling in sensory populations with adaptive encoding](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3495)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Sharp sensory information exponents and the constant cost of a random equal split

**Full solution.** Both optimal leading coefficients of log₂ N are min{(1+β)/2,1}, and every leading optimizer attains that shared coefficient. For β<1 every leading optimizer loses exactly one bit asymptotically in shared information. For β>1 the loss tends to 2.57706255 bits if the full information is within o(1) of capacity. I give the additive full-information constants including a finite-block characterization at β=1, the fixed-gain design criterion and the posterior-width exponent in fixed stimulus units.

The main proof uses only monotonicity and independence for the bounded split loss. The sharper results in constants.md and critical.md distinguish leading from additive optimization. Neuron identities are known for each split. Posterior width here refers to its typical log scale. The root mean posterior variance is also controlled for the explicit realizing design.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy 2.2. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Problem motivation and the half-log benchmark https://arxiv.org/abs/2309.13898 (especially Section IV).

Fisher and mutual information in neural coding https://pubmed.ncbi.nlm.nih.gov/9744895/ and https://arxiv.org/abs/1611.01414.

Text and data CC BY 4.0. Code Apache-2.0.
