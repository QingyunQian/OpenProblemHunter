# PC-1381 · A hidden five-pulse return in the PXP automaton and its continuous-time clock

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin of the approximate period halving of period-three PXP revivals](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1381)

**Full solution**. Explain the approximate factor of two by a mechanism connecting the automaton to the continuous return signal.

The period-three state has an exact return after five alternating single-sublattice pulses. Sampling only after pairs misses it. A translation-assisted square root of the circuit gives that same return amplitude at every pulse count, with a controlled continuous-time limit. The corresponding time estimate is $`5\pi/4`$. At $`L=24`$ the actual PXP peak lies between 3.54888 and 3.54891.

This is a return-signal mechanism. It predicts an approximate scale, with an appreciable residual shift. It neither assumes nor proves unique adiabatic tracking of five eigenvectors through the many-body spectrum.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
