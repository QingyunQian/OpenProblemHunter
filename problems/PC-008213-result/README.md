# PC-8213 · Gravity acting on the emitted matter wave can give either sign of the collective sensing advantage

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Delay-enhanced sensing of gravitational acceleration with matter-wave emitters in a vertical optical lattice](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8213)

**Full solution**. Numerical and analytic answer for uniform acceleration, one excitation, two trapped sites with a lowest tight-binding band coupled to a quadratic untrapped continuum. Readout uses the two emitters alone.

At fixed time the shared versus separate continuum QFI ratio changes from 2.664 to 0.741 on doubling detuning at separation 10. At separation 7 and unit detuning, increasing coupling from 0.36 to 0.50 takes it from 1.283 to 0.526. The larger gain is mostly in the unconditional binary survival readout.

These are converged model calculations with finite-step diagnostics, not interval certificates or fits to the experimental lattice. They concern a fixed probe and elapsed time, with no optimization over initial states or full-field measurement.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
