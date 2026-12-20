# PC-5369 · When a distant clock resolves four interventions in a gravitational switch

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

In a stationary two-branch weak-field implementation, the external control retarded times separate linearly with the proper waiting time while propagation offsets stay bounded. We give a finite-resolution condition, a four-slot acyclic network with the exact switch Kraus operators, and an obstruction for inaccessible or recorded slots. The distant reference alone does not decide the answer.

An operational solution in a specified semiclassical two-geometry model. Requires reversible control and routing hardware. It does not assume that a spacetime theorem for a fixed order applies directly to superposed metrics, or that a closed proper-time lab grants external control.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Exact rational timing test, all 256 programmed gate settings, an interference sign test and four instrument blocks. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-5369](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5369)
- [The distant observer question](https://arxiv.org/abs/2505.21797)
- [Vilasini and Renner, Theorem 2](https://arxiv.org/html/2408.13387v2)
- [Closed laboratories](https://arxiv.org/abs/2605.08351)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
