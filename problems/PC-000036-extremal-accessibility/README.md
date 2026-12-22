# PC-36 · Independent-product entropy thresholds for Kerr–Newman endpoints and a conditional leakage test

For independently calibrated hole and exterior factors, a comparison to an ideal extremal endpoint at charges $Q_f,J_f$ requires a net exterior entropy increase of at least $A_i/4-\pi\sqrt{Q_f^4+4J_f^2}$. We give the exact charge and angular-momentum boundary at fixed exterior allowance. A separate finite apparatus model bounds leakage from a stipulated projector.

Conditional partial result. The entropy coordinate is for independent products. No joint equilibrium calibration of coupled black-hole and field states, or physical certification of zero surface gravity by a projector, is assumed to have been derived.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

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

### Additional sources for the revision

[Lieb and Yngvason](https://arxiv.org/pdf/1403.0902) · [Ticozzi and Viola](https://www.nature.com/articles/srep05192)
