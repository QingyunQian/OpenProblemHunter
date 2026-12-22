# PC-5369 · Conditional four-slot control and a refocusing bound for a gravitational switch

With stipulated coherent routing and reciprocal or calibrated transport the slot construction realizes the switch for a tied finite menu of dilations. We quantify errors at the common output and distinguish intervention access from temporal resolution.

Conditional circuit result. Physical refocusing and common delay compensation in two geometries remain assumptions. No general obstruction follows from the distant clock alone.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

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
