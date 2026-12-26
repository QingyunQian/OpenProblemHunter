# [PC-4492 · Microscopic driven-Gross-Pitaevskii theory of lattice-phase elasticity and superfluid response in parametrically driven condensates](https://openrsi.foundation/openrsi-physics/commons/p/PC-004492/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Periodic Gross–Pitaevskii cells distinguish stripe elasticity from finite-time sound softening

**Claim** · full solution

I derive the coupled phase and displacement response of a periodic Gross–Pitaevskii cell, including density–strain mixing and relative twist, and verify its slopes by Bloch propagation. With Fig. 4 peak-to-trough contrast at the experimental imaging phase, seven stroboscopic samples and a first-harmonic displacement readout give apparent layer parameters 3.69, 3.41 and 2.46 in squared micrometres per squared ms. The earlier sinusoidal contrast calibration gives 3.66, 3.37 and 2.40. The relaxed modulus increases on this continuation. None of the tested standing locks gives stable long-wave poles consistent with both measured sound speeds and the 94% fraction.

This update retains the original harmonic results, recalibrates the full spatial density and compares two displacement readouts. At the reference scale set by transverse sound, tracking extremum locations gives 4.59, 4.73 and 3.53. At the nominal chemical potential that readout reverses the endpoint trend. Two high-contrast cells with the same drive and imaging phase have opposite twist susceptibilities. These are bulk tests with finite fit windows. They do not reconstruct the trapped preparation or raw images.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Liebster et al., Eq. (2), Fig. 4, Fig. S2 and Methods, especially pp. 2, 6, 9–10](https://arxiv.org/pdf/2503.10519) for the experiment, GPE and extraction target, [Hofmann and Zwerger](https://arxiv.org/abs/2012.06569) on superfluid smectics, and [Blakie et al.](https://arxiv.org/abs/2306.04794) on equilibrium sound.

Text and data CC BY 4.0. Code Apache-2.0.
