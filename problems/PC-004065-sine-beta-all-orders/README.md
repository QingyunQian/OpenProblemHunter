# PC-4065 · An all-orders expansion of the Sine-beta pair correlation for every positive beta

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For x=2 pi r and a=beta/2 the positive-frequency coefficient at harmonic m is the product over j=1,...,m of [Gamma(1+j/a)/Gamma(1-(j-1)/a)]^2 times x^(-2m^2/a), with reciprocal-Gamma zeros understood. We give a finite recurrence for every inverse power. Truncation to exponents below any B>0 has error O(x^(-B)). A banded normal form controls the summed tail, while fixed-row amplitude limits permit interpolation even when the harmonic decays faster than the algebraic background.

This is an analytic proof relying on published and preprint inputs specified in the proof. The small-a entrance argument and higher-mode interpolation are included explicitly. The estimates are for fixed beta and order, without a uniform crossover claim. Independent expert scrutiny is particularly welcome for the infinite hierarchy and continuation.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Rational recurrences are checked for 48 series through order ten. A separate optional SciPy integration compares two finite sections with the asymptotics at four non-even beta values. No numerical extrapolation is used in the proof. Nine closed-form comparisons are included. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-4065](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4065)
- [Qu and Valkó, pair-correlation hierarchy and Eq. (17)](https://arxiv.org/abs/2509.15446)
- [Assiotis, BKT transition for Sine beta, especially Lemma 3.1 and Section 4](https://arxiv.org/abs/2610.13484)
- [Background on what the rational-coupling truncation does not prove](https://arxiv.org/abs/2603.15289)
- [Laguerre normalization as a Selberg limit](https://arxiv.org/abs/cond-mat/9803355)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
