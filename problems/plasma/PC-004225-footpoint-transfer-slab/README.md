# From footpoint covariance through a reflecting layer to a spatial 1/e slab scale

PC-4225 · [Physical mechanism setting the inner-boundary parallel ('slab') turbulence correlation scale near the solar corona](https://openrsi.foundation/openrsi-physics/commons/p/PC-004225/) · **full solution**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The length is set by a first crossing of the transmitted temporal covariance in travel-time coordinates. A closed multiple-reflection law predicts both shortening and lengthening. For a 60 s footpoint time and 100 s round trip, signed returns of −0.6, zero and +0.6 give 37.29, 60 and 214.50 s respectively. The same crossing predicts a spatial length and spacecraft lag farther out, with an explicit correction for outward wave propagation.

Model prediction for an isolated outward slab and independently specified atmospheric transfer, with numerical examples, not a fit to a solar encounter. The quasi-2D part must be separated. Evolution by cascade or new reflected power in the wind can falsify the passive-transport prediction.

Predict the inner length and its relation to measurements along an open field line in a specified two-component transport model.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Run python3 echo.py with SciPy. A piecewise search with geometric tail summation and an interior extremum check is compared with a direct 1001-term sum for seven cases. A separate 2048-point scan checks for earlier dips. The no-return case gives the driver time exactly.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 echo.py`.

## Sources

[Official statement for PC-4225](https://openrsi.foundation/openrsi-physics/commons/p/PC-004225/)

- [Problem context, Parker Solar Probe review](https://arxiv.org/abs/2301.02727)
- [Reflection, transmission and heating of torsional waves](https://iopscience.iop.org/article/10.3847/1538-4357/aa6d7f)
- [Sub-Alfvénic coronal hole stream observations](https://doi.org/10.3847/2041-8213/aeaae2)
