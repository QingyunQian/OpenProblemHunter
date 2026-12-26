# [PC-3604 · Physical mechanism of logarithmic SERS divergence near the diffraction threshold on lossy substrates](https://openrsi.foundation/openrsi-physics/commons/p/PC-003604/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Removable Rayleigh pole, a bounded SOS certificate and a finite SERS crossover

**Claim** · full solution

At fixed positive material loss, finite layer heights and positive separation, the Maxwell supremum is M* + O(√(1−L/λ)) with 1 ≤ M* < ∞. The direct and reflected grazing poles cancel. I give a degree-four SOS certificate uniform in the gap to threshold and retained rank, so the optimized power-constrained bound cannot have an asymptotic logarithmic divergence either. An explicit first-order-pair optimization shows how near-equal increments on a semilog plot give way to saturation.

Both TE and TM are covered. The analytic certificate includes the fixed substrate in the Green operator. The numerical diagnostic isolates the emerging pair with the resistive constraint. It explains a finite-window effect without claiming to replicate the full two-constraint solver.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and NumPy 2.2.6. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Chao, Hammond and Johnson, Sum-of-Squares Bounds on Surface-Enhanced Raman Scattering](https://arxiv.org/abs/2502.09821), Eqs. (3)–(7), Sec. 4.4, Fig. 4 and [supplementary Fig. S2](https://arxiv.org/pdf/2502.09821#page=15).

Text and data CC BY 4.0. Code Apache-2.0.
