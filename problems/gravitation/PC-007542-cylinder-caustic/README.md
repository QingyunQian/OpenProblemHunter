# PC-7542 · A cut-conjugate cylinder counterexample for the four-dimensional causal-set wave operator

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007542/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [AI session record](trace/codex_session_redacted.jsonl) · [Summary log](log.md)

The answer is negative. On a smooth complete spatial cylinder times a line, two oppositely directed rays meet at their first conjugate endpoint. A quartic term in the minimizing energy gives a Mellin singularity at 9/7. The four-layer polynomial does not annihilate it. For a nonnegative smooth bump away from the observation point the density-normalized contribution cannot remain bounded.

Read the proof for the uniform estimates, competing lift and sign argument. Run `python3 -B verify.py` with SymPy to reproduce the algebra and exact rational bound on the hypergeometric series.

## Sources and scope

- [Belenchia, Benincasa and Dowker](https://arxiv.org/abs/1510.04656) establish flat and conditional curved limits. The counterexample concerns the extension beyond the regular light-cone hypotheses.
- [Surya](https://arxiv.org/abs/1903.11544) reviews the far and near light-cone regions of the causal-set continuum limit. The calculation uses the signed kernel in the problem, including its full density exponent.

Text and data CC BY 4.0. Code Apache-2.0.
