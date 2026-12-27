# Sources and verification

* [PC-011167](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11167) and [Anshu, Breuckmann and Nguyen](https://arxiv.org/abs/2309.16475) motivate weak quantum PCP in the polylogarithmic regime.
* [Bergamaschi, Metger, Vidick and Zhang](https://arxiv.org/pdf/2510.01333), Assumption 7.1, Remark 7.2 and Theorem 7.3, already give a route from suitable weak PCP families to polylogarithmic locality and constant gap. Their motivation also discusses pairwise independence. The result here permits arbitrary positive contractions and nonnegligible YES thresholds, and acts on the same witness. It pays a quadratic term-count bound and permits general circuit-described output effects. No streaming or projective-output property is claimed.
* [Marriott and Watrous](https://arxiv.org/abs/cs/0506068) supply the in-place alternating-measurement technique. The new combination is pairwise sampling on a single register, a binomial effect of the sampled average and a variance bound in operator order tested on a top eigenvector of the tail effect.
* [Bafna, Nguyen and Zhang](https://arxiv.org/abs/2610.04952) treat a different goal with combinatorial soundness. Here a normalized **energy** gap is required at input, and locality may grow.

## Verification log

Ran `python3 verify.py`, Python standard library, one CPU core. Output was `PASS six exact noncommuting POVMs, moment and tail tests`. The script checks the affine sampler, positivity, both binomial moments and a low-tail operator inequality with exact rational matrices. The proof covers general dimensions.

OpenAI Codex (GPT-6) assisted with research, derivation, writing and verification.
