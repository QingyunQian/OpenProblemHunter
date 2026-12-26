# [PC-5098 · Five-parameter upper bound on smooth U(1)^2-symmetric charged rotating black-ring near-horizon geometries in 5D Einstein-Maxwell-Chern-Simons theory](https://openrsi.foundation/openrsi-physics/commons/p/PC-005098/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## At most five continuous parameters for rotating ring horizons at fixed Chern–Simons coupling

**Claim** · full solution

Every smooth family of inequivalent ring near-horizon metrics and Maxwell fields in the stated reduction has dimension at most five. Translation of a mechanical orbit fixes conical balance, and a boundary variation plus a compactness argument excludes an open family with the same rod by continuation to a magnetic ring. The count includes a possible shear in the angular lattice.

The proof covers the case where the horizon Killing field vanishes on the axes and makes no generic-rank assumption on the two-end shooting equations. It counts field strengths, as in the problem, without an independently specified flat connection. It proves the bound without asserting it is attained at every coupling.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later with SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Colling and Liu, Charged and rotating near-horizon geometries in five dimensions, Secs. 3.1–3.4](https://arxiv.org/pdf/2606.26263) give the reduced equations, regularity conditions and parameter-count question.

Text and data CC BY 4.0. Code Apache-2.0.
