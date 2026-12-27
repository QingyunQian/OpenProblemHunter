# PC-7967 · Size crossover, cancellation and first-passage statistics from correlated matrix charges

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7967) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

A canonical tape of two-dimensional charge carriers gives a threshold-time transform and a finite-contact mean error bound. For uniform branch differences the effective rate crosses from quadratic to linear size growth with charge-domain length. Perfect anticorrelation cancels it for even bodies.

Whole specified-model amplification question. The correlation kernel comes from the preparation, and the physical time is derived from constituent contributions rather than matrix dimension.

A chosen trace model, with an explicit small-contact condition. The time to a confidence threshold is distinct from infinite-time exact reduction.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3 standard library.

## References

[Related PC-10940 contact model](https://github.com/OpenRSI-Foundation/physics-commons/issues/10481), [Adler](https://arxiv.org/abs/hep-th/0206120), [effective record dynamics](https://arxiv.org/abs/2610.10569). [Projected dynamics](https://arxiv.org/abs/2609.10571).
