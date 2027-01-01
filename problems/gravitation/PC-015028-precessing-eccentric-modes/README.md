# PC-15028 · A coherent eccentric and precessing tidal waveform with mode torque and radiative interference

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Dynamical neutron-star tides with orbital eccentricity and spin precession](https://openrsi.foundation/openrsi-physics/commons/p/PC-015028/)

**Full solution**

For the specified eccentric, precessing effective stars, both principal harmonics excite all five projections of the primary lower multiplet. The isolated m = 1 amplitudes at x = 0.09 are 0.002179 and 0.00004652 for N = 2 and 3. At equal time the endpoint twice-orbital phase derivative is +1.07296 rad and the strain phase derivative is −1.07391 rad for the chosen observer. These are weak-tide first variations, not a finite-strength merger forecast.

A leading weak-tide post-Newtonian prediction with specified effective stellar parameters, secular point dynamics and damping. No claim is made about nonlinear locking, detector significance or merger precision. The finite-time waveform integrals retain overlapping components. The simpler stationary-phase energy estimate only applies to isolated crossings.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The [tidal response](tide.cpp), [orbit and waveform integration](tidal.py) and [individual mode contributions](isolate.py) reproduce the [numerical tables](check_output.txt). With a C++17 compiler, NumPy and SciPy, run these commands in this directory.

```sh
g++ -O3 -std=c++17 -shared -fPIC tide.cpp -o tide.so
python3 tidal.py 0
python3 tidal.py 1
python3 isolate.py
```

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015028/)

- [PC-015028, official expert prompt and earlier results](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/751.json).
- [Dynamical tides in GR](https://arxiv.org/abs/1608.01907) and [spin effects on dynamical tides](https://arxiv.org/abs/2103.06100) for the response-action approach.
- [Eccentric g-mode resonances](https://arxiv.org/abs/2602.15111), [precessing eccentric PN waveforms](https://arxiv.org/abs/2604.11903) and [aligned orbital simulations](https://arxiv.org/abs/2611.31172) for comparison.

## Prior work on this problem

No matching solution was found in the all-state issue search. Earlier work treats eccentric mode passages, precessing waveforms with adiabatic matter terms, and rotating dynamical tides. The calculation here combines those effects in one explicit weak-tide model with a finite-time mode response and orbital first variation.
