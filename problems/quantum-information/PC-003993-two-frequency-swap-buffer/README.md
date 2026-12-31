# PC-3993 · A heralded two-span frequency-bin relay with an explicit timing budget

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Preserving broadband timing correlations through a quantum repeater](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/)

**Full solution**

A two-colour Bell projection at the relay transmits the sum of the segment delays to a coherence between the endpoint photons. Two frequency separations and a coarse envelope resolve phase wraps. For two 1 km segments and the specified buffer, source, detection and reciprocity tolerances, the joint finite-sample 99% bound on clock offset is 0.744 ps rounded up, including 0.30 ps of residual delay and phase allowance. No classical message time or source trigger time enters the fine estimate.

This is a theoretical construction with simulated quantum detection records and explicit hardware tolerances. It is not an experimental report. The delay memory is fixed-time and lossy. No repeater rate advantage, asynchronous queue or uncalibrated absolute time transfer is claimed.

## Reproduction

From submission/ run `python3 verify.py` with the standard library. It checks the optical amplitudes and timing, computes confidence and rate bounds, then samples the swapped photon density with a fixed seed for a complete synthetic two-way run.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/)

[1] [Quantum Protocols for Time Synchronisation and Distribution](https://arxiv.org/abs/2604.10243), on timing bandwidth, repeater bottlenecks and detector requirements. [Fiber-optic two-way quantum time transfer](https://doi.org/10.1103/PhysRevA.100.023849) on reciprocal delay cancellation.

[2] [Two-color Bell states heralded via entanglement swapping](https://arxiv.org/abs/1910.06506) and [frequency-resolved swapping of pulsed pairs](https://arxiv.org/abs/2102.03485). These establish the two-colour relay primitive, not this timing budget.

[3] [Fiber loop quantum buffer for photonic qubits](https://doi.org/10.1088/1367-2630/ad6703). Delay lines as photonic quantum memory. The construction below uses single-pass buffers with a prescribed readout time.
