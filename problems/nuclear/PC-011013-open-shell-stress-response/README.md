# PC-11013 · A self-consistent weak-pairing response law for spherical nuclear stresses and shell kinks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nucleon pairing effects on pressure, shear profiles, and shear radii in spherical open-shell nuclei](https://openrsi.foundation/openrsi-physics/commons/p/PC-011013/)

**Partial result**

The leading open-shell stress shift is a radial metric derivative of the diagonal pairing matrix element evaluated along the unpaired self-consistent branch. I give the pressure, shear, mass, D-term and radius derivatives and the change of the discrete shell kink. For density-independent pairing in a frozen orbital model the off-shell occupations start quadratically, so occupation smearing alone can miss the leading order. The closed-shell curvature threshold is optimized over the chemical potential to impose the second-order number constraint.

These results give endpoint derivatives and sign tests, without a DD-ME2 isotope-chain run at physical pairing strength. They require an isolated spherical multiplet, a specified stress coupling of the pairing functional and smooth constrained response. Near crossing shells and shape changes require a larger active space.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011013/)

- [Official PC-011013](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/550.json), [Hatta, Oishi and Oka](https://arxiv.org/abs/2605.12023).
- [Duguet et al., zero-pairing limit of HFB states](https://arxiv.org/abs/2006.02871).

## Prior work on this problem

The source presents unpaired nuclear stress moments. The finite anomalous density in the open-shell HFB zero-pairing limit is established. I use it in mixed metric and pairing derivatives at fixed particle number, including the constrained normal response and the change in the mass prefactor. I found no solution under this question ID.
