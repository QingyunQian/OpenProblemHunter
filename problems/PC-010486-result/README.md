# PC-10486 · Two-sided coherent-information bounds separating both signs for untruncated squeezed cats

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sign of coherent information for three-component squeezed cat codes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10486)

**Partial result**. Certifying regions of both signs at the specified variance for the actual infinite-dimensional input. The regions include a weak-displacement wedge and both squeezing signs at a common displacement. No claim of a complete phase diagram or negativity on the entire unsqueezed half-line.

At displacement 4.25 the coherent information in bits lies strictly between $`-1.2\cdot10^{-8}`$ and $`-9\cdot10^{-9}`$ at zero squeezing, exceeds $`0.00039`$ at $`\tanh r=-3/4`$ and exceeds $`0.0000015`$ at $`\tanh r=21/25`$. I certify neighborhoods and a separate negative region $`0<\alpha\le0.1,\ |\tanh r|\le\alpha^2/10`$. A dimension-two continuity estimate makes both cutoffs quantitative. The positive-squeezing contribution extends positivity to an **untruncated** input. Both squeezing signs were already certified at finite input cutoff in Table S1 of the source paper. The unsqueezed intervals proved here are only $`0<\alpha\le0.1`$ and $`|\alpha-4.25|\le10^{-12}`$. The remaining unsqueezed line, boundaries of the positive regions and the general sign mechanism remain open.

The finite certificate uses fixed-point rotations and an inertia count with a backward-error proof. The unknown sign outside these regions is left open. The exploratory floating-point scan selects centers only.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
