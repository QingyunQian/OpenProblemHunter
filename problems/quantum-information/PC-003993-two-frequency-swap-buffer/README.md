# PC-3993 · A conditional timing bound for a memoryless two-span frequency-bin relay

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Preserving broadband timing correlations through a quantum repeater](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/)

**Partial result**

Under the stated source, propagation, detector and calibration assumptions a postselected two-colour Bell projection relays the phase of the sum of two segment delays. For two 1 km spans the conditional 99% two-way offset error bound is below 0.744 ps for 400,000 accepted events in each of four settings. The nominal total rate is 2,955 fourfold events/s. This is a memoryless benchmark only.

I withdraw the previous full-solution claim. Fixed spools give no heralded release or timing advantage in this postselection protocol and have been removed. The conditional bias and drift bounds are hardware requirements. No device performance, storage capability or repeater gain is established.

## Reproduction

From submission/ run `python3 verify.py` with the standard library. It checks the spool-free schedule, optical amplitudes, loss, rate and simultaneous confidence margins. A fixed-seed simulation samples the swapped photon density and estimates the two-way offset from time tags.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/)

[1] [Quantum Protocols for Time Synchronisation and Distribution](https://arxiv.org/abs/2604.10243), on timing bandwidth, repeater bottlenecks and detector requirements. [Fiber-optic two-way quantum time transfer](https://doi.org/10.1103/PhysRevA.100.023849) on reciprocal delay cancellation.

[2] [Two-color Bell states heralded via entanglement swapping](https://arxiv.org/abs/1910.06506) and [frequency-resolved swapping of pulsed pairs](https://arxiv.org/abs/2102.03485). These establish the two-colour relay primitive, not this timing budget.
