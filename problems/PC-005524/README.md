# PC-5524 · An inverse SDP with certified frequency and stress gaps below 7e-8 on a bar mesh family

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5524) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

General elementwise stress and first-frequency constraints admit a moment outer bound. On a variable-section member with design-dependent mass an inverse LMI gives an exact convex reformulation. Rational primal and tangent certificates give relative gaps below 7×10⁻⁸ for 8, 32, 128 and 512 elements, including joint constraints.

Proves containment, benchmarks the stress-only, frequency-only and combined cases, and measures the cost of bound verification separately from primal verification. The large initial secant gaps are reported too.

## Reproduction

Run `python3 -B verify.py` for [deterministic results](trace/check.txt) or add `--time` for CPU costs as in the [sample log](trace/timing.txt). Python standard library only.

The cost and tightness study is for an axial finite-element benchmark with uniaxial von Mises stress, not for a general multiaxial topology. Timings are indicative.

## Sources

[Performance bounds](https://arxiv.org/abs/2410.20375), [frequency-constrained frame optimization](https://arxiv.org/abs/2405.08894).
