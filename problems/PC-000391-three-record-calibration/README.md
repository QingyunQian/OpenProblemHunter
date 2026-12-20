# PC-391 · A three-record test for Everettian credences with a dimension-free stability bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For pre-readout prices of binary record tickets, let δ bound price changes between ticket experiments interconverted by a reversible change of inaccessible records that leaves the settlement bit unchanged. Coherent prices then differ from Born weights by at most 2δ in total variation. Every larger discrepancy exposes a concrete finite comparison using at most three auxiliary outcomes per step. Unitary evolution by itself does not prescribe the observer principle.

A conditional resolution in an explicitly defined account of observation. It neither derives the existence of credence from the Schrödinger equation nor shows that branch-sensitive preferences are logically inconsistent.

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
