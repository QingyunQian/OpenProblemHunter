# [PC-5641 · Microscopic boundary-instability mechanism for fractional, nonlinearity-induced, and non-adiabatic nonlinear pumping](https://openrsi.foundation/openrsi-physics/commons/p/PC-005641/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Stable nonlinear transport and a certified strong-Kerr breakdown of finite-rate quantization

**Claim** · full solution

Tao, Zhang and Xu already report instantaneous stability and adiabatic transport in the fractional and trivial-band examples. My finite-ring verification certifies stability between samples and shows why an imaginary-boundary-mode jump count misses these displacements. In a separate two-stroke pump with on-site Kerr strength 1.8 the frozen branch remains gapped, yet the displacement at stroke duration 6 changes from the linear 0.999161 to 0.714884 and the 10% tolerance is crossed between 16 and 16.1, certified by polynomial residual bounds.

The pair-density term alone produces scalar phases over this cycle. The new strong on-site Kerr calculation materially changes transfer and the displacement. The counterexample tests the proposed jump predictor, without ruling out actual instability-driven jumps in other models.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt).

## Sources

[Bestler and Zilberberg](https://arxiv.org/abs/2508.12101) give the motivating kink mechanism. [Tao, Zhang and Xu, Figs. 2 and 3](https://arxiv.org/pdf/2502.06131) give the modulated AAH parameters and the prior observations of instantaneous stability and agreement of slow evolution with the adiabatic transport predictions. See also [Tao, Wang and Xu](https://arxiv.org/abs/2409.19515) on nonlinear transport deviating from the linear band prediction.

Text and data CC BY 4.0. Code Apache-2.0.
