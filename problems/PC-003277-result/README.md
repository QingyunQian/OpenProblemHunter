# PC-3277 · Two unit-cell localizers recover both inversion parity counts without a symmetric termination

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Crystalline spectral-localizer markers using a unit-cell symmetry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3277)

**Full solution**. One-dimensional Hermitian band systems with a local inversion representation in the chosen cell convention. Only a finite interior patch is used. The external termination and even the total number of cells can be asymmetric.

I construct two finite polynomial localizers from a cell involution and the hopping stencil. Their signatures give the sum and difference of the occupied inversion characters at zero and pi. I give a finite truncation certificate, a local perturbation test and an obstruction to using the cell involution alone.

Protection requires the symmetry of the local bulk rule or control of its deviation. A cell representation without hopping information cannot determine topology. I make no claim of a symmetry-protected eigenvalue at an arbitrary external edge.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
