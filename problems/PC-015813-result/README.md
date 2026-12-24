# [PC-15813 · All-size overlap forces exact gauge equivalence of normal square PEPS](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15813)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** For every error below $`\sqrt2`$ one can take $`f(\varepsilon)=0`$. A single local support mismatch forces exponential decay of overlap in the area along a blocking subsequence, even without a gap or uniform injectivity constants.

The argument is in proof.md. The independent tests cover intermediate claims. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Question 12 https://arxiv.org/abs/1903.09439

Exact normal PEPS fundamental theorem https://arxiv.org/abs/1804.04964

Text and data CC BY 4.0. Code Apache-2.0.
