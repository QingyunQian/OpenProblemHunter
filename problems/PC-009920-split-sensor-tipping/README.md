# PC-9920 · Identifying isolated thresholds, response times and signed tipping links with split weak moments

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

A row-wise rank test gives identifiability, including unknown response times. A cubic correction and two independent readouts remove errors-in-variables bias from the estimating moment. In a four-element process simulation with 32:1 time scales, the mean over 12 replicates of the maximum threshold error at noise SD 0.01 is 0.02171 versus 0.22569 reusing a readout. Omitting common forcing gives a spurious coupling error of 0.24756 even with clean data. A separate forcing tests first crossings.

Validation uses the reduced Earth-system process equations with declared synthetic parameters, not observational calibration or a climate forecast. Recovery requires calibrated states, adequate excitation and independent readout errors. No exact support guarantee at high noise.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Standard-library RK4 generator, Simpson weak moments, signed unrestricted fits, noise replicates and held-out crossing predictions. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-9920](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9920)
- [Wunderling et al., equations 1 and 2](https://esd.copernicus.org/articles/12/601/2021/)
- [Review of interaction evidence](https://esd.copernicus.org/articles/15/41/2024/), [methods overview](https://arxiv.org/abs/2511.01168)
- [Weak-form parameter estimation and identifiability](https://link.springer.com/article/10.1007/s11538-026-01639-x)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
