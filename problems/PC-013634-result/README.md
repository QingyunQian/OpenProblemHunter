# [PC-13634 · A unique entropy maximizer below the density ceiling without a Gibbs specification](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13634)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** In every dimension take density 1/2 and pair correlation 5/4 at every nonzero displacement. The exact density ceiling is 4/5. The unique maximal-entropy law is an equal mixture of two product measures and has no continuous version of its single-site conditional probability.

The argument is in proof.md. The independent tests cover intermediate claims. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Kuna, Lebowitz and Speer, section 7 question 4 https://arxiv.org/abs/math-ph/0612075

Small-correlation regime for comparison https://arxiv.org/abs/0903.0432

Text and data CC BY 4.0. Code Apache-2.0.
