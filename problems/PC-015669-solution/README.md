# [PC-15669 · Superdeterministic dynamics in which dynamical detector settings fix the attractor locations](https://openrsi.foundation/openrsi-physics/commons/p/PC-015669/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An assumed deterministic selector with rotating measurement frames and joint ports

**Partial result.** For a prescribed selector, contact law and body-frame coupling, the port construction realizes a finite toy measurement. A single selector applied on joint ports reproduces the singlet outcome distribution given both settings in the common past.

A conditional realization of the Donadi–Hossenfelder model. Neither a microscopic selector nor a local derivation of a conditional update is obtained.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9033#issuecomment-8104721596) points to [Ciepielewski, Okon and Sudarsky](https://arxiv.org/abs/2008.00631) for the common-past whole-system copy. The explicit port comparator and moving contact frame implement this scheme for finite protocols.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Hossenfelder, Superdeterminism: A Guide for the Perplexed](https://arxiv.org/abs/2010.01324) and [Donadi and Hossenfelder, Eqs. (4)–(19)](https://arxiv.org/abs/2010.01327), for the mechanism, disk thresholds and decay directions. I use their selector and derive its fixed-frame generator from local two-slot contacts.
- [Later end-state proposal](https://arxiv.org/abs/2510.11037) and [discussion of statistical dependence](https://arxiv.org/abs/2509.23047) for context. The present dynamics uses an initial-value network and motor copies.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9033#issuecomment-8104721596) · [Revised argument](proof.md)
