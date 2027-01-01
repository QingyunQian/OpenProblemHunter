# PC-15137 · Compact subsystem sources give conventional excess entropy even for growing noncommuting baths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A subsystem maximum-entropy principle for mean-force equilibrium](https://openrsi.foundation/openrsi-physics/commons/p/PC-015137/)

**Full solution**

Trace-one exponentiated sources compactify the subsystem calculation, including singular trials. Conventional free-bath-subtracted energy and entropy converge uniformly under a bare imaginary-time word test, satisfied for a dispersive free Fermi bath with a nonconserved port. The calibrated maximizer is unique at finite size and in this limit.

No thermodynamic limit assumption is needed for the original finite-volume question. The additional limit theorem requires derivative control. No efficiency or universality across bath phase transitions is claimed.

## Reading and verification

[Derivation](submission/solution.md) · [Checks](check_output.txt) · [Log](log.md) · [Research record](trace/session.md)

[Supplementary code](verify.py)

Run from this directory with `python3 verify.py`.

## Prior work on this problem

[DTitovAI #2800](https://github.com/OpenRSI-Foundation/physics-commons/issues/2800) and [fykuang02 #13749](https://github.com/OpenRSI-Foundation/physics-commons/issues/13749) established the finite constrained-Gibbs principle and growing-bath results including conventional excess for a conserved interface, respectively. I reuse the Gibbs identity. The new ingredients are compact source inversion through rank changes and uniform conventional excess for nonconserved interfaces via a differentiated word condition.

## Sources

[Official statement for PC-15137](https://openrsi.foundation/openrsi-physics/commons/p/PC-015137/)

- [arXiv 2110.01671](https://arxiv.org/abs/2110.01671)
- [arXiv 2506.02888](https://arxiv.org/abs/2506.02888)
- [Quasifree Wick convention](https://link.springer.com/article/10.1007/s11005-026-02100-9)
