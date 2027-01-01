# PC-2483 · Identifying a radial electromagnetic coupling from four recombination-edge features of a Kerr disk

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Self-consistent relativistic radiative-transfer model of black-hole X-ray reflection spectra with varying fundamental constants](https://openrsi.foundation/openrsi-physics/commons/p/PC-002483/)

**Full solution**

I obtain a complete reflection spectrum by quadrature for an illuminated optically thin hydrogenic skin with a two-parameter radial fine-structure profile. Its free-bound continuum has four ideal spectral singularity locations at two radial edges. They determine inclination and both coupling coefficients locally, independently of the smoothly varying ionization weights. I derive the error propagation, the rank loss with one radius and an explicit open set of Kerr configurations where the inversion works.

This is in-principle identifiability within a specified reduced-atom, single-interaction model, with known radial edges and Kerr parameters. It assumes cold ions, nonzero edge strengths and ideal spectral information. It supplies no telescope bound or sensitivity claim for a realistic optically thick atmosphere. Collisional broadening, unknown radial truncation and vanishing ion abundance can compromise the test.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002483/)

- [Official expert problem PC-002483 in shard 124](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/124.json) and [source correction #14556](https://github.com/OpenRSI-Foundation/physics-commons/issues/14556).
- [Bambi, varying alpha and the iron line](https://arxiv.org/abs/1308.2470), [Uzan's constants review](https://arxiv.org/abs/2410.07281) and [Davis, Gregory and Jha](https://arxiv.org/abs/1607.08607) for the distinction from screened mass variation.
- [Kaastra et al., thermal radiation processes](https://ned.ipac.caltech.edu/level5/Sept08/Kaastra/Kaastra3.html) for photoionization and inverse recombination. The reduced atom and the inversion below are specified independently.

## Prior work on this problem

The matching issue #14556 corrected the description of screened scalar hair. I found no PC-2483 solution in the all-state search. The original iron-line proposal motivates the experiment. The new discriminator uses the continuum calculated from the same local coupling as the ion populations and lines.
