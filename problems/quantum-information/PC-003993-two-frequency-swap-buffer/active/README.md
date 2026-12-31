# PC-3993 · A herald-selected four-turn memory and a two-way clock observable

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/) · [Memoryless benchmark](https://github.com/QingyunQian/OpenProblemHunter/tree/40301f4a9e384fa246c44e001de56182592ba4fe/problems/quantum-information/PC-003993-two-frequency-swap-buffer) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15703#issuecomment-8246984586)

A switched 400 m loop holds the first relay photon for 2–8 µs until an independent pair-ready flag commands retrieval. Across two 1 km links it transfers two 2 GHz windows spanning up to 42 GHz and gives 439.76 nominal fourfolds/s, 2.454 times the best preset release with the same switch and opportunity budget. Matching opposite directions by storage time gives a conditional 99% clock error below 0.584 ps for 160000 matched pairs per frequency.

This solves the theoretical construction under the stated channel model. The demonstration is synthetic. Event-ready sources, gate quality, dispersion equalization, 2 ps detector jitter, clock stability, relay metrology and residual link asymmetry are explicit requirements. I have no experimental confirmation that the combined design meets them. The matched comparison fixes one first-source attempt per frame, allowing multiple second-source attempts.

The [previous memoryless calculation](https://github.com/QingyunQian/OpenProblemHunter/tree/40301f4a9e384fa246c44e001de56182592ba4fe/problems/quantum-information/PC-003993-two-frequency-swap-buffer) in [#15703](https://github.com/OpenRSI-Foundation/physics-commons/issues/15703) established the two-colour timing law. The new protocol uses a real-time release decision before interference, a different estimator, branch-resolved rates and a local calibration procedure. Its hardware specifications differ from the benchmark.

## Reproduction

Run `python3 -B submission/verify.py` with Python 3.12 and its standard library. The simulation is seeded. The verifier checks the optical paths, controller, loss and confidence inequalities as well as one sample of paired time tags. The analytic result does not use the simulated error as a bound.

[Derivation](submission/solution.md) · [Output](check_output.txt) · [Log](log.md) · [Research record](trace/session.md)

## Sources

[1] [Quantum Protocols for Time Synchronisation and Distribution](https://arxiv.org/abs/2604.10243) and [Fiber-optic two-way quantum time transfer](https://doi.org/10.1103/PhysRevA.100.023849) for background on timing and reciprocity.

[2] [Two-color Bell states heralded via entanglement swapping](https://arxiv.org/abs/1910.06506) and [frequency-resolved swapping of pulsed pairs](https://arxiv.org/abs/2102.03485) for the relay primitive.

[3] [Fibre-loop quantum buffer](https://doi.org/10.1088/1367-2630/ad6703) and [temporal multiplexing with heralded photons](https://doi.org/10.1088/2040-8986/aa979e) for physical precedents. All parameters above are model specifications. No cited experiment is asserted to meet them in combination.
