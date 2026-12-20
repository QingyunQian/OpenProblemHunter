# PC-4547 · A held-out test of sign independence inside a measured XXZ spectral shoulder

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For L=12, W=0.40 the spin shoulder half-height width is 8 mean spacings. In new disorder samples, within disjoint windows of width 6 sample spacings the signed cycle statistic is 8.73 conditional standard deviations from the independent fair-sign null. Even Chebyshev plus a three-test union bound gives p <= 0.0394. We also report null results and loss of scale resolution.

Finite-size evidence only. The test concerns conditional sign independence for a specified density wave. It does not measure an asymptotic independence exponent or identify the slowest mixed energy and spin eigenmode. The ramp estimate is sensitive to convention and sampling.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The standard-library check reads the archived summaries and held-out data, recomputes crossings and significance bounds and exhausts a four-level sign ensemble. NumPy/SciPy scripts regenerate the data. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-4547](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4547)
- [Review and disorder crossover context](https://arxiv.org/abs/2403.07111)
- [Ceven et al., ladder comparison](https://arxiv.org/abs/2609.24602)
- [Dymarsky, in particular Eq. (17)](https://arxiv.org/abs/1804.08626)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
