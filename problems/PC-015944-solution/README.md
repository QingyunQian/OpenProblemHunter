# [PC-15944 · Ergoregion instability of horizonless rotating polariton flows and its imprint on spontaneous emission](https://openrsi.foundation/openrsi-physics/commons/p/PC-015944/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A loss threshold, nonlinear vortex splitting and gated vacuum sidebands for a driven polariton disk

**Claim** · full solution

In a specified pinned charge-three vortex with zero radial flow, the only unstable azimuthal pair is m = ±2. The bare growth rate is about 0.01728 in interaction units. At amplitude loss 0.004, the initial linear amplification leads to a central unit vortex and two separating vortices, followed by loss of the bright state in seeded nonlinear evolution. The photon spectrum has growing, radially shared sideband frequencies near ±0.287. A finite-gate calculation includes initial and continuously injected vacuum. At loss 0.025 this instability is quenched.

Numerical prediction for a specified single-component cavity with reflecting confinement and a matched coherent drive. Vacuum spectra describe the linear window, while vortex trajectories follow deterministic seeded mean-field dynamics. No calibration to a particular sample or universal nonlinear attractor is assumed.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Polariton analogue-gravity proposal](https://arxiv.org/abs/2311.01392), [stabilized vortex experiment](https://arxiv.org/abs/2507.14539) and [Giacomelli and Carusotto on the conservative instability](https://doi.org/10.1103/PhysRevResearch.2.033139).

Text and data CC BY 4.0. Code Apache-2.0.
