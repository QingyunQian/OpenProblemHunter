# PC-12519 · A rotating photoelectron harmonic reads the orthogonal quadrature

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012519/)

A one-colour, one-helicity few-cycle driver translates the argument of a displaced bright mode into a rotation of the angular spectrum. An isotropic target gives exact rotational covariance in the field limit. A nonzero harmonic is demonstrated by a strong-field calculation and tested against amplitude fluctuations and electron counting noise.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Use Python 3 and NumPy. `python -B verify.py` checks the supplied angular spectra and repeats the synthetic shot test. `python -B verify.py --full` regenerates the spectra by compiling [sfa.cpp](sfa.cpp) with g++ (C++17), then performs the same tests. No downloads or experimental data are used. The supplied [sfa.txt](sfa.txt) records the number of time steps, peak field scale, phase in radians and the 64 or 84 angular cell weights in order from azimuth zero.

## References

- [Ma et al., displaced-BSV electron noise and phase question](https://arxiv.org/pdf/2610.31811)
- [Dietrich, Krausz and Corkum, coherent carrier-phase readout](https://opg.optica.org/ol/abstract.cfm?uri=ol-25-1-16)
- [Li et al., distinct two-colour approach](https://arxiv.org/abs/2610.16077)

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
