# PC-8213 · Acceleration-dependent reversals in emitter-only matter-wave sensing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Delay-enhanced sensing of gravitational acceleration with matter-wave emitters in a vertical optical lattice](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8213)

**Partial result**. Two trapped emitters and a quadratic matter-wave continuum in the lowest-band model. The new numerical comparison varies the acceleration being sensed. An explicit local emitter measurement attains the QFI at a calibrated operating point.

For $`T=20`$, $`H=0.001`$, $`(d,J)=(10,0.5)`$ and $`g=(0.0125,0.025,0.04)`$, the shared-to-separate emitter QFI ratios are $`(2.782,2.664,0.183)`$ at detuning 1 and $`(0.403,0.741,1.295)`$ at detuning 2. Thus the advantage reverses in opposite directions on the two detunings. Among 64 triples the respective gain counts are 15, 23 and 27. Five triples gain at the middle acceleration and lose at both endpoints. The earlier time and joint-readout comparison is specific to $`g=0.025`$.

The survey uses a stated resolution and a mesh-change diagnostic. It does not certify the number of continuum roots or optimize over all initial states. The optimal local readout depends on the nominal acceleration. This is a uniform force model, not a tidal-gradient calculation.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

The [full parameter map](map.csv) includes the joint QFI. To reproduce it run `g++ -O3 -std=c++17 map.cpp -o sweep && ./sweep > repeat.csv`. Compare numerically to six decimal places, allowing last-digit rounding.

For the new [acceleration sweeps](force.csv) run `./sweep force > repeated-force.csv` using the executable above. The first 322 rows are the matched cuts and the last 192 the three surveys. Compare numerically, allowing floating-point rounding.
