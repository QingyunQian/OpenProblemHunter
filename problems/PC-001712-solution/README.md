# [PC-1712 · Universal corner and cone contributions at a three-dimensional Mott transition](https://openrsi.foundation/openrsi-physics/commons/p/PC-001712/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A cube logarithm and a conical double logarithm at the 3D spinon–rotor Mott point

**Claim** · full solution

For the continuous upper-critical XY parton theory with one unit-charge rotor the variance contains +log(L/a)/(4π⁴) on a cube and −cos²(α) log²(L/a)/(128π² sin α) per circular tip of half-angle α. Straight dihedral edges have a nonuniversal length term. I derive the physical equal-time current coefficient including screening by the neutral Fermi surface, an individual-vertex formula for simple polyhedra, and a tip formula for general smooth spherical profiles.

A critical-theory prediction with screened short-range physical interactions, a regular spinon density response and flow to the stated XY fixed point. I give the leading singular terms, allowing lower logarithms from residual marginal interactions. No microscopic claim that a particular material realizes that fixed point.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Wu](https://arxiv.org/abs/2404.04331) treats critical Fermi surfaces in two spatial dimensions. [Podolsky et al.](https://arxiv.org/pdf/0811.2218) formulate the 3D Mott parton theory. [Wu et al.](https://arxiv.org/pdf/2605.13971) give parallelotope fluctuation formulas and raise the 3D metallic critical case. Related fluctuation results include [Herviou et al.](https://arxiv.org/abs/1809.08252) for Dirac and Weyl systems and [Liang et al.](https://arxiv.org/abs/2510.25840) for O(3) criticality.

Text and data CC BY 4.0. Code Apache-2.0.
