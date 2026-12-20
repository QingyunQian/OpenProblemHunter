# PC-36 · An entropy meter for Kerr–Newman equilibria and a separate finite-resource extremality test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

A calibrated comparison preorder uses composition without splitting a black hole into scaled copies. It yields area/4 plus exterior entropy. Its continuous extension allows some extremal endpoints. For exact finite-resource transitions, a proper extremal sector has a strictly positive leakage floor given by a spectral tail, even if the entropy comparison permits the endpoint.

An axiomatic semiclassical answer with a regulated exterior and a restricted faithful-input quantum apparatus. It assumes a proper extremal sector in that apparatus. It does not infer a spectrum of quantum gravity or prohibit classical collapse.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Kerr–Newman derivatives, weighted scaling, an entropy-permitted extremal endpoint and two exhaustive permutations for the leakage floor. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-36](https://openrsi.foundation/openrsi-physics/#commons/p/PC-36)
- [Lieb and Yngvason](https://arxiv.org/abs/cond-mat/9708200), [Saida on black-hole thermodynamics](https://arxiv.org/abs/1303.4462)
- [Wreszinski and Abdalla on the third law](https://arxiv.org/abs/0710.4918), [quantum cooling](https://arxiv.org/abs/1911.06377)
- [Charged collapse](https://arxiv.org/abs/2211.15742), [vacuum Kerr gluing](https://arxiv.org/abs/2610.35836), [quantum extremality discussion](https://arxiv.org/abs/2609.26875)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
