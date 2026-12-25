# PC-2677 · Localization-resolved counting on finite open lattices and a separable example

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Incorporating subleading O(L^j) higher-order and hybrid skin modes into higher-dimensional non-Bloch spectral potential theory](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2677)

**Partial result**. Partial finite-volume method, with a shape-dependent hierarchy computed for separable chain sums only. The general reconstruction of subextensive spectra from bulk symbols and terminations remains open.

The marked potential uses already computed finite eigenvalues and root spaces, so its Laplacian returns the counts by construction. It organizes integer multiplicities even with Jordan blocks. The separable example gives an independent hierarchy with surface-order states compressed to smaller skeletons. A singular-gap test below supplies a finite-precision margin for the concentration counts at a supplied spectral point.

This is an OBC reconstruction method with spatial input. It does not infer the location of modes from the unmarked scalar determinant or assume that a size-independent Weyl expansion exists. Degenerate spaces are treated by a variational count.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
