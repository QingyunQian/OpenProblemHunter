# [PC-3427 · Thermodynamic hydrogen trap diagrams across temperature, pressure, stress, and concentration](https://openrsi.foundation/openrsi-physics/commons/p/PC-003427/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Hydrogen trapping and conditional reentrance in a reduced pinned screw-core model

**Partial result.** The nominal three-basin model at 300 K and zero shear has a hard-core window [−354.1, −200.4] meV. The return transition disappears within the quoted H2 or easy-site uncertainties. Including three H1 alternatives leaves two transitions with central exclusion and only one with independent occupancy.

Reduced model only. Hydrostatic pressure enters through an assumed host pV shift. The shear derivative and sensitivity to multiple occupancy are the contributions here. Stabilization of a hard core by hydrogen is prior work.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9273#issuecomment-8107588403) requested the H1 and uncertainty tests and pointed to the earlier [hydrogen-induced stability change, Section II](https://arxiv.org/abs/1912.09313).

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Hydrogen Trapping and Embrittlement in Metals](https://arxiv.org/abs/2404.07736) for context.
- [Itakura et al.](https://arxiv.org/abs/1304.0602), three-basin comparison and core cost for relaxed binding inputs. Their equal-population comparison has no net binding change.
- [Hydrogen segregation around a straight screw dislocation in bcc iron](https://arxiv.org/abs/2606.26782) for recent configuration-resolved thermodynamics and the importance of easy cores.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9273#issuecomment-8107588403) · [Revised argument](proof.md)
