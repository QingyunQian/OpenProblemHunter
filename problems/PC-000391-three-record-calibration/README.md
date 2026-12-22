# PC-391 · Conditional Everettian ticket calibration with a finite three-record audit

For pre-readout prices of binary record tickets, let δ bound price changes between ticket experiments interconverted by a reversible change of inaccessible records that leaves the settlement bit unchanged. Coherent prices then differ from Born weights by at most 2δ in total variation. Every larger discrepancy exposes a concrete finite comparison using at most three auxiliary outcomes per step. Unitary evolution by itself does not prescribe the observer principle. With step-dependent comparison errors and imperfect same-menu addition the bound extends to a geometric sum.

Conditional theorem. Why observers should use additive fair prices and accept payoff equivalence across inaccessible records is an additional normative question that remains open.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Exact-fraction audits of a competing power rule on 1,711 three-record distributions and explicit binary refinements. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-391](https://openrsi.foundation/openrsi-physics/#commons/p/PC-391)
- [Wallace on subjective likelihood](https://arxiv.org/abs/quant-ph/0312157) and [decision-theoretic assumptions](https://arxiv.org/abs/0906.2718)
- [Sebens and Carroll on self-location](https://arxiv.org/abs/1405.7577)
- [Zurek on environment-assisted invariance](https://arxiv.org/abs/quant-ph/0211037)

Original text and data under CC BY 4.0. Original code under Apache-2.0.

### Additional sources for the revision

[Wright and Weigert](https://arxiv.org/pdf/1808.08091) · [Badora, Theorem 1](https://doi.org/10.1007/s00025-022-01735-z)
