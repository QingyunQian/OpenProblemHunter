# PC-4662 · Three shear delays and distinct onset exponents from a single multistage damage clock

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

A finite-zone random network and its continuum survival law give explicit delay predictions at common preparation depth m. The creep onset exponent is (2m−1)/(3m), compared with 2 for step-strain loss and 3 for cyclic failure. Across three preparation depths and three loads per protocol we compare all 27 predictions with direct rupture histories for 20 independent samples of 4096 zones per preparation. A common damage law need not imply common time exponents.

An existence answer for one mesoscopic amorphous solid in simple shear. Preparation is controlled by initial bond stability. No claim of experimental verification or generic exponents for other glasses, rebinding or shear bands.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Compare survival-integral predictions with finite stochastic burst histories and cyclic integration. The recorded table includes means and sample standard deviations. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-4662](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4662)
- [Creep and initial stability](https://arxiv.org/abs/2501.17952)
- [Delayed yielding in oscillatory shear](https://doi.org/10.1103/PhysRevLett.132.168202)
- [Absorption and fatigue](https://arxiv.org/abs/2610.29615)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
