# [PC-4628 · Self-consistent energy-momentum tensor and D-term of an extended particle coupled to general relativity](https://openrsi.foundation/openrsi-physics/commons/p/PC-004628/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A nonlinear gravitating monopole with a calculable stress form factor and matching ambiguity

**Claim** · full solution

The flat BPS monopole has zero spatial stress. On its regular gravitating continuation, the scalar charge q is fixed by the ADM mass variation and drops below the unit magnetic charge. In isotropic linearized-Einstein-tensor matching the full metric gives D(−Q²) ∼ π M [7(GM)² + 4πG(1−q²)]/(4GQ). A second conserved matching changes the coefficient while keeping the same ADM mass.

The Einstein–Yang–Mills–Higgs solution is on the known weak-gravity branch. The unbroken Maxwell sector is included. The extraction is a specified static stress convention, without asserting a unique local gravitational stress or an invariant sign under changes of field variables.

**Magnetic orientation specified.** The revised proof writes the magnetic vector as minus the spatial dual of the field strength for this ansatz. This fixes the sign in the square completion. A Cartesian check has been added. The stresses and form-factor conclusions are unchanged.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy and SciPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [The 2020 problem source](https://arxiv.org/abs/2006.06602) and [Stress in static force fields and the sign of the D-term, Sec. IV.1](https://arxiv.org/abs/2609.33151) for motivation and earlier linearized work.
- [Oliynyk, Theorem 8.3 and Corollary 8.4](https://arxiv.org/pdf/0810.3735) for the regular gravitating continuation of the BPS monopole.

Text and data CC BY 4.0. Code Apache-2.0.
