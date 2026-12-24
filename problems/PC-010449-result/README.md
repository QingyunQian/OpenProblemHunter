# PC-10449 · Conditional velocity weakening from an activity-dependent threshold in a reset diffusion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Velocity weakening at vanishing flow rate in Hébraud–Lequeux-type stress models of unvibrated frictional granular flow](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10449)

**Partial result**. An added constitutive assumption about local failure gives weakening. With fixed threshold the same local analysis gives strengthening at the coupling considered.

If the threshold drops by c times the square root of the activity-generated diffusivity, c greater than one gives a negative infinite initial slope. A finite negative derivative instead requires exact leading cancellation and a suitable next coefficient.

This does not solve the fixed-threshold problem. The finite-slope example tunes a threshold implicitly to prescribe the flow curve. No general stability conclusion is inferred.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
