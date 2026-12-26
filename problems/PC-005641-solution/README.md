# [PC-5641 · Microscopic boundary-instability mechanism for fractional, nonlinearity-induced, and non-adiabatic nonlinear pumping](https://openrsi.foundation/openrsi-physics/commons/p/PC-005641/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Stable transport and finite-rate loss without a boundary instability

**Claim** · full solution

A validated continuation of two published nonlinear AAH pumps gives 1 and 1/2 cell per cycle respectively with no imaginary Bogoliubov mode anywhere on the followed branches. Both linear pumps have only trivial bands. I also obtain an exact speed-dependent breakdown criterion and a perturbation bound in a two-stroke nonlinear pump. The empty instability list is compatible with both nearly lost and exact transfer.

The validated adiabatic branches refer to periodic rings of 30 and 40 sites. Doubling and finite-rate AAH tests are numerical. The analytic finite-rate criterion is for one cycle from a prepared compact soliton. The results disprove a general imaginary-mode jump predictor and leave its use for genuine metastability losses intact.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Bestler and Zilberberg](https://arxiv.org/abs/2508.12101) give the motivating kink mechanism. [Tao, Zhang and Xu, Figs. 2 and 3](https://arxiv.org/pdf/2502.06131) give the modulated AAH parameters and the earlier transport results. See also [Tao, Wang and Xu](https://arxiv.org/abs/2409.19515) on nonlinear transport deviating from the linear band prediction.

Text and data CC BY 4.0. Code Apache-2.0.
