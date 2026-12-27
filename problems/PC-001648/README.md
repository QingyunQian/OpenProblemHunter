# PC-1648 · Stress-resolved spectra on both sides of the peak in a screened active nematic

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1648) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

In a co-rotational calculation with equal active and screening lengths, the 160 grid gives rising energy slopes 2.97 and 1.69 in successive infrared and shoulder windows, with transverse stress slopes -0.02 and -0.99. The falling slope is sensitive to mesh refinement.

Separate the exact screened mobility contribution from total stress, then compare three box lengths, time blocks, a second seed and a resolution control. This explains how a near-cubic range can coexist with an apparent 5/3 shoulder.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Block slopes](trace/check.txt) give fitted bin counts, stress and energy.

Partial. The far infrared is noisy and the falling band is not resolution independent. I do not infer an infinite-volume exponent or claim an exact replication of the earlier simulation.

## Sources

[Alert, Casademunt and Joanny](https://arxiv.org/abs/2104.02122), Sec. 4.3.1, [defect contributions](https://arxiv.org/abs/2411.18214).
