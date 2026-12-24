# [PC-90821 · Lattice entropy stability from heat capacity on 12–30 K](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90821)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** Both logarithmic exponents lie in $`[0.1027,0.1085]`$, of width $`0.0058<0.01`$. I construct nonnegative perturbations of the true Debye component by taking jumps across a Stieltjes cut, suppress all temperature harmonics in the data band, and retain an entropy endpoint term. A separate disk potential argument certifies the other side with rational arithmetic.

This meets the explicit interval criterion. It neither assumes the floating-point 0.1028 estimate nor claims equality of the two exponents. The checking program for the separate finite-error benchmark is not a checker for this exponent question.

See the [proof](proof.md), [work log](log.md) and [redacted activity](trace/activity.jsonl). Run `python3 -IB check.py` from this directory with Python 3.10 or later (standard library), and compare with [output.txt](output.txt). The checks illustrate parts of the proof. The problem has expert verification.

## Sources

Problem, definitions and interval criterion https://github.com/OpenRSI-Foundation/physics-commons/issues/4414

Original harmonic measure approach https://github.com/wjw12/openrsi-phonon-dos-heat-envelope/tree/9b7f569df7f112cc01b828bcd450f3990c5177cb

Hyperbolic partial fractions https://dlmf.nist.gov/4.36

Text and data CC BY 4.0. Code Apache-2.0.
