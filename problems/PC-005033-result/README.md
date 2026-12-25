# PC-5033 · No joint axial and positive radial photon eigenstate for any of the three radii in the dilation-packet convention

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Joint axial, radial and helicity eigenstates of the Pryce–Bacry photon operators](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5033)

**Full solution**. All three choices of radial operator, both helicities, arbitrary axial coordinate and strictly positive radius. Generalized states are defined by locally square-integrable spectral packets as detailed below.

An axial eigenvector has the same radial amplitude at every longitudinal momentum, up to a scalar phase. The two large longitudinal momentum limits force azimuthal number zero. The three radial equations then separately contradict that common amplitude. For the boost radius the obstruction is the nonzero second-order term in a weighted norm identity.

The convention includes ordinary cylindrical Bessel waves. Singular distributions concentrated on the momentum axis and functionals whose compact dilation packets fail to belong to transverse L2 are outside this formulation. The finite check only illustrates the final norm defect.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

[Original session extracts and separate revision tests](trace/record.md). The additional derivation is dated in [proof.md](proof.md#additional-derivation-25-december-2026).
