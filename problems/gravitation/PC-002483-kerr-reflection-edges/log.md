# Research log for PC-2483

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

A centroid can move under a change of weights alone. The thresholds of the model recombination continua can instead leave fractional-power features whose locations remain fixed under smooth reweighting. The rate calculation and geodesic quadrature supply both the locations and the weights. The weak-field annulus shows the derivative test has a nonempty domain.

## Verification

The rate matrix has determinant P₁(A+P₂)+WP₂. Summing the population equations gives net balance with the bare nucleus. The image transfer uses the cubic energy-intensity factor and the emission cosine in the comoving frame. Integration of a step at a regular radial boundary with a quadratic angular extremum yields a three-halves power. The log ratio at one radius eliminates the local binding energy, while the two log products have independent profile derivatives if the radii differ. The finite-width and absorbing-substrate assumptions are stated explicitly.

## Scope

This is in-principle identifiability within a specified reduced-atom, single-interaction model, with known radial edges and Kerr parameters. It assumes cold ions, nonzero edge strengths and ideal spectral information. It supplies no telescope bound or sensitivity claim for a realistic optically thick atmosphere. Collisional broadening, unknown radial truncation and vanishing ion abundance can compromise the test.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002483/)

- [Official expert problem PC-002483 in shard 124](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/124.json) and [source correction #14556](https://github.com/OpenRSI-Foundation/physics-commons/issues/14556).
- [Bambi, varying alpha and the iron line](https://arxiv.org/abs/1308.2470), [Uzan's constants review](https://arxiv.org/abs/2410.07281) and [Davis, Gregory and Jha](https://arxiv.org/abs/1607.08607) for the distinction from screened mass variation.
- [Kaastra et al., thermal radiation processes](https://ned.ipac.caltech.edu/level5/Sept08/Kaastra/Kaastra3.html) for photoionization and inverse recombination. The reduced atom and the inversion below are specified independently.

## Prior work on this problem

The matching issue #14556 corrected the description of screened scalar hair. I found no PC-2483 solution in the all-state search. The original iron-line proposal motivates the experiment. The new discriminator uses the continuum calculated from the same local coupling as the ion populations and lines.

## Revision · 2027-01-01 06:22:49 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17280#issuecomment-8271402880)

Specified the one-electron regime and showed explicitly how a varying rest threshold can mimic the inferred coupling.

Ideal identifiability only for an optically thin, single-interaction, one-electron reflection model with known mass, spin and radial edges.
