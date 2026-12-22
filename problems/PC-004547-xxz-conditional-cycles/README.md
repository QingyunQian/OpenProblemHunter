# PC-4547 · An XXZ joint sign-null test with paired taper and dependence controls

Both original scripts used a Gaussian amplitude with standard deviation $D/12$ in spacing units. We reran 2,364 spectra with this and $D/6$ on the same draws. At $L=12,W=0.40$ the ramp/width-A ratio moves from 5.100 to 3.566. In the separate 80-sample stream the signed statistic is 8.733 joint-null standard deviations, giving a three-test Chebyshev bound below 0.0394 only under joint conditional fair-sign independence across as well as within blocks. The conservative bound allowing arbitrary cross-block covariance does not reject.

Partial finite-sample result. The original significance claim tests a joint conditional null and does not identify a within-block independence scale.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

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
