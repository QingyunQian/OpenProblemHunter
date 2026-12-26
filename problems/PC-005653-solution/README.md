# [PC-5653 · Optimal Pareto frontier jointly maximizing inductance and quality factor of planar inductors](https://openrsi.foundation/openrsi-physics/commons/p/PC-005653/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An attainable inductance and magnetic-Q frontier for a 16-mask planar frame process

**Claim** · full solution

I derive the sharp envelope as a convergent sequence of driven Maxwell sheet solves and a finite record scan. I evaluate it across all 16 allowed etch masks for a 5 mm square single-turn process at 100 MHz and 0.10 ohm per square. The numerical frontier has three steps with Q about 3.29, 3.25 and 3.17 up to inductances about 5.09, 5.67 and 6.50 nH respectively. Each record comes with an attaining mask. I keep the fixed feed and return, radiated and dissipated power, and the fixed-current magnetic energy derivative in the same solve.

The sharp construction is for the specified symmetric frame fabrication class and ideal distributed two-terminal bridge. The reported continuum step locations and subresonance audit use mesh and frequency convergence evidence without interval certification. No extension to arbitrary free-form metal patterns is claimed.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Maximum Q-factor of planar inductors](https://arxiv.org/abs/2604.20497), concluding design question and Appendix A, Eqs. (10)–(13) for magnetic energy and Q.

Text and data CC BY 4.0. Code Apache-2.0.
