# [PC-3427 · Thermodynamic hydrogen trap diagrams across temperature, pressure, stress, and concentration](https://openrsi.foundation/openrsi-physics/commons/p/PC-003427/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Two stress-shifting hydrogen transitions in a pinned bcc iron screw-core model

**Claim** · full solution

I construct a reservoir-equilibrated map for a coherently pinned bcc Fe screw core using three relaxed-site estimates and a continuous core displacement. Unequal site populations produce an easy–hard–easy sequence despite zero net binding change at equal populations. At 300 K the hard-like window in chemical potential relative to host insertion moves from [−354.1, −200.4] meV to [−368.5, −188.6] meV at +0.2 GPa resolved shear. I derive the number of crossings for all tabulated slices, test the predicted stress derivatives by re-minimization and compute site binding, occupancy and gas fugacity ratios.

The result is for a pinned, coherent, three-basin adiabatic model interpolating constrained relaxed endpoint data. Internal displacements are minimized in the harmonic approximation. This is a material-model prediction with explicit independent-site, volume and pinning assumptions. It is not a new atomistic measurement or a claim that unconstrained iron must show this sequence.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Hydrogen Trapping and Embrittlement in Metals](https://arxiv.org/abs/2404.07736) for context.
- [Itakura et al.](https://arxiv.org/abs/1304.0602), three-basin comparison and core cost for relaxed binding inputs. Their equal-population comparison has no net binding change.
- [Hydrogen segregation around a straight screw dislocation in bcc iron](https://arxiv.org/abs/2606.26782) for recent configuration-resolved thermodynamics and the importance of easy cores.

Text and data CC BY 4.0. Code Apache-2.0.
