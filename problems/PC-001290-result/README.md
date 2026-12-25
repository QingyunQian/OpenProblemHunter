# PC-1290 · Orientation tomography with dissimilar clocks including a second-order boost channel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Lorentz-symmetry tests with differently oriented, dissimilar optical clocks](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1290)

**Full solution**. Ratio response, coefficient isolation, benchmark comparison accuracy and an isotropic-coefficient test for a Yb ion and scalar Sr clock. General unequal tensor responses are included.

Interleaved axis differences reconstruct a five-component tensor without calibrating a scalar clock offset. The orbital first harmonic isolates the three mixed components, and the second harmonic after a spatial subtraction tests the time-time coefficient. The most stringent spatial comparison here requires fitted fractional uncertainty below about $`9.5\times10^{-19}`$.

Sensitivities refer to fitted orientation contrasts in an ideal co-located design and the cited laboratory benchmarks, not a claim of world-best bounds. Work in the electron convention with photon coefficients fixed and other sectors held fixed. Field-direction-dependent systematic errors must be independently bounded.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
