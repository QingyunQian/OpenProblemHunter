# [PC-12908 · Lower-edge exponent for the nodal-volume law of separable billiards](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12908)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An inverse-square-root lower edge for a separable planar billiard with confocal walls

**Full solution.** No. A thin Dirichlet cell bounded by confocal ellipses and hyperbolas has a product eigenbasis and a limiting law in the specified growing wavenumber windows. Its density is asymptotic to $`C(\sigma-\sigma_{\min})^{-1/2}`$, with an explicit positive prefactor. The length map has a unique nondegenerate interior minimum. This differs from exponent zero in two dimensions.

An analytic counterexample. The code evaluates the limiting-law constants and the two branches at small positive gaps. A direct multiplicity count handles the prescribed windows.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy and SciPy. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

S. Gnutzmann and S. Lois (problem context, cuboid statistics), https://arxiv.org/abs/1212.4666.

S. R. Jain and R. Samajdar, review of nodal statistics, https://arxiv.org/abs/1709.03650. The counterexample uses direct separation and Sturm oscillation.

Text and data CC BY 4.0. Code Apache-2.0.
