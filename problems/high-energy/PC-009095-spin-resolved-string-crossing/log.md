# Research log for PC-9095

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The crossing calculation was separated into a gauge-sector projection, a rank-one spin test and a conditional yield. The ordered sweep and the finite-time perturbation bound distinguish a resolved splitting from exact degeneracy.

## Verification

The color overlap is 3/9. Summing the three pulled-back Gram matrices gives the identity. At fixed sector the squared couplings sum to the same total, while the PP kernel has dimension three. Counting two pseudoscalars in PP and one in PV gives the numerator 5 + 3x after cancellation. The one-flavor probabilities sum to 1 − x⁴. The finite-time estimate uses a two-site perturbation norm at most 3|J|/2 on an interval of length 2T.

## Scope

The sweep is a driven strong-coupling experiment with pinned endpoints, explicit spin exchange and stable on-site mesons. It does not derive the hyperfine interaction or a time profile for relativistic light jets. The result tests sufficiency within this regime. A continuum QCD determination of the light-flavor fractions remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009095/)

- [Official PC-009095 statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/454.json) and [hyperfine generator model](https://arxiv.org/abs/2201.06316).
- [Drummond on string breaking in strong coupling](https://arxiv.org/abs/hep-lat/9805012) and [lattice QCD evidence for mixing](https://arxiv.org/abs/hep-lat/0001015).
- [Exact Demkov–Osherov probabilities, Sec. III.B of arXiv:1609.06285](https://arxiv.org/pdf/1609.06285) and [finite-duration caveats](https://arxiv.org/abs/1010.1280).

## Prior work on this problem

The hyperfine prescription of arXiv:2201.06316 assigns generator weights. Strong-coupling string–meson mixing and the Demkov–Osherov crossing formula are established results. I resolve the spin channels of a gauge-covariant link transition into two inequivalent crossing problems, including the incoming-spin selection in the two-pseudoscalar channel. I did not find a previous PC-9095 solution in the issue search.
