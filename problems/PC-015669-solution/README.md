# [PC-15669 · Superdeterministic dynamics in which dynamical detector settings fix the attractor locations](https://openrsi.foundation/openrsi-physics/commons/p/PC-015669/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Moving detector frames, nonlinear port selection and a local collision limit for deterministic collapse

**Claim** · full solution

I construct a common-past deterministic model for finite quantum protocols. A moving detector frame fixes the attracting rays at contact. Pairwise blank-slot rotations and nonlinear area comparators produce the Donadi–Hossenfelder decay generator in the stopped-frame limit. The winner obeys an exact attraction equation. Averaging recovers the Born and instrument rules in the ideal pulse limit, including Bell correlations via synchronized causal copies.

The price is explicit measurement dependence, high hidden memory, postulated intensity response and selector ensemble, and a conditional routing rule for the unmeasured system. The model has finite-speed causal messages, a preferred scheduling convention and no claim of Lorentz invariance or total energy conservation. It is an existence construction with exact initial correlations.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Hossenfelder, Superdeterminism: A Guide for the Perplexed](https://arxiv.org/abs/2010.01324) and [Donadi and Hossenfelder, Eqs. (4)–(19)](https://arxiv.org/abs/2010.01327), for the mechanism, disk thresholds and decay directions. I use their selector and derive its fixed-frame generator from local two-slot contacts.
- [Later end-state proposal](https://arxiv.org/abs/2510.11037) and [discussion of statistical dependence](https://arxiv.org/abs/2509.23047) for context. The present dynamics uses an initial-value network and motor copies.

Text and data CC BY 4.0. Code Apache-2.0.
