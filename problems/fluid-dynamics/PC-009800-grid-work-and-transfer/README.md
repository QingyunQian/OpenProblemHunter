# PC-9800 · Obstacle work, inverse transport and phase pulsing in a forced condensate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009800/) · [Solution](proof.md) · [Verifier](verify.py) · [Output](check.txt) · [Public research log](log.md)

The forcing-band budget gives different answers for direct grid work, accumulation in time and a spectral bump. During weakly damped grid arrest the band gains 8.15 units, with 13.75 from the potential and net transfer from lower nonzero modes into the band. At tenfold damping the band exports 11.53 to those modes. Six phase pulses after grid removal instead give a 3.49-fold compensated excess with negative direct incompressible impulse work. Continuity tests with measured cluster fractions and a vortex normalization check delimit where the estimate fails.

## Reproduction

Run `python3 -IB verify.py` with NumPy and SciPy. This checks the [per-snapshot terms](budget.npz), integrated balances and first checkpoint, and prints both comparison windows. Use `python3 -IB verify.py --generate` to replace that file by a full single-thread CPU regeneration. The first nine arrays are the main and switch-off cases, next four are core and band sensitivities, final two are pulsed. Columns in order are band energy, external, uniform, low, high, longitudinal, kinetic remainder, interaction, damping, total derivative, low energy, vortex and cluster counts, paired count, twice the pair Bessel sum, regularized IR, band, UV, band with exponent 3, mean density, the four unregularized coefficients, unregularized band energy and density times cluster and total counts. Time step for diagnostics is 0.2. Pulses have an extra post-jump sample at the same time.

## Sources and scope

[Bradley and Anderson, Eqs. (29)–(41) and grid experiment](https://arxiv.org/abs/1204.1103) · [Reeves et al., Figs. 3–4](https://arxiv.org/abs/1209.5824) · [Point-vortex transport comparison](https://arxiv.org/abs/1411.5755)

Finite-time numerical determination with explicit closure error. The tests do not claim a stationary cascade, the original large-box data, a unique partition of quantum pressure or a universal critical damping rate.

Text and original data CC BY 4.0. Code Apache-2.0.
