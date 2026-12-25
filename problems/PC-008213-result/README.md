# PC-8213 · Time-dependent emitter-only gravity sensing with retarded matter waves

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Delay-enhanced sensing of gravitational acceleration with matter-wave emitters in a vertical optical lattice](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8213)

**Full solution**. Numerical and analytic answer for uniform acceleration, one excitation, two trapped sites with a lowest tight-binding band coupled to a quadratic untrapped continuum. Readout uses the two emitters alone.

Emitter-only readout at $`T=20`$ gives a shared-to-separate QFI ratio of 2.664 at $`(d,J,D)=(10,0.5,1)`$ but only 0.741 at twice the detuning. The latter rises to 1.489 at $`T=25`$. This gain is time and readout dependent. At the first point the joint atom-field ratio is 0.904 at $`T=20`$. The numerical map covers 64 parameter triples, three times and two hopping choices. It does not locate exact phase boundaries.

These are converged model calculations with finite-step diagnostics, not interval certificates or fits to the experimental lattice. They concern a fixed probe at three specified times. The joint QFI is included without optimizing probe states or constructing an optimal detection scheme.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

The [full parameter map](map.csv) includes the joint QFI. To reproduce it run `g++ -O3 -std=c++17 map.cpp -o sweep && ./sweep > repeat.csv`. Compare numerically to six decimal places, allowing last-digit rounding.
