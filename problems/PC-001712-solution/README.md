# [PC-1712 · Universal corner and cone contributions at a three-dimensional Mott transition](https://openrsi.foundation/openrsi-physics/commons/p/PC-001712/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Physical charge screening and a tetrahedral logarithm at the 3D spinon–rotor Mott point

**Claim** · full solution

At the upper-critical XY parton point I find that the longitudinal constraint preserves the unit rotor’s equal-time |k|³ coefficient, so the familiar corner and cone laws carry over to electric charge despite the neutral Fermi surface, and I derive the regular tetrahedron to cube log-amplitude ratio 1/2 + 5π√3/12. The cube and skew-box amplitudes follow from Wu et al., Eqs. (9)–(12), with C_J = 1/(4π⁴), and match the magnitude with opposite sign in Herviou, Le Hur and Mora, Eq. (81). Their Eq. (80) already gives the circular tip coefficient up to q_e, and Estienne et al. give its CFT angle dependence.

A critical-theory prediction with screened short-range physical interactions, a regular spinon density response and flow to the stated XY fixed point. I give the leading singular terms, allowing lower logarithms from residual marginal interactions. No microscopic claim that a particular material realizes that fixed point. Straight edges between flat faces have a cutoff-dependent length term. The established box and circular-cone formulas are prior results.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt).

## Sources

- [Herviou, Le Hur and Mora](https://arxiv.org/abs/1809.08252), Eqs. (80)–(81), for the Weyl-node comparison. [Estienne, Stéphan and Witczak-Krempa](https://arxiv.org/abs/2102.06223) for the CFT cone law.
- [Wu et al.](https://arxiv.org/pdf/2605.13971), Eqs. (9)–(12), for the full parallelotope formula with the current coefficient.
- [Podolsky et al.](https://arxiv.org/pdf/0811.2218) for the 3D Mott parton theory. [Wu](https://arxiv.org/abs/2404.04331) for charge composition at a critical Fermi surface in two dimensions. [Liang et al.](https://arxiv.org/abs/2510.25840) for related O(3) criticality.

Text and data CC BY 4.0. Code Apache-2.0.
