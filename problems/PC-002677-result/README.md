# PC-2677 · Spatially marked determinant potentials for subextensive and hybrid skin spectra

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Incorporating subleading O(L^j) higher-order and hybrid skin modes into higher-dimensional non-Bloch spectral potential theory](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2677)

**Full solution**. Finite-size reconstruction on arbitrary lattice polytopes, with distributional limits for families with a limiting measure. Localization is specified by a spatial concentration threshold. Algebraic and proper eigenspaces are distinguished.

A probe determinant yields an integer spectral measure for each spatial concentration test, even with coincidences and Jordan blocks. Nested skeleton differences separate corner, hinge, surface and interior counts. The logarithmic potentials retain their spectral multiplicities at any count scale. A solvable product with a nonunitary gauge exhibits a surface-order family compressed onto a smaller skeleton.

This is an OBC reconstruction method with spatial input. It does not infer the location of modes from the unmarked scalar determinant or assume that a size-independent Weyl expansion exists. Degenerate spaces are treated by a variational count.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
