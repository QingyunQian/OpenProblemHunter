# PC-1582 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- Around 21:24, checked the stated finite-width annular domain and the allowance of any iterate. Inspected the square map near the parabolic point.
- By 21:26, searched for Hénon Herman rings, small cycles and complex KAM for a map tangent to the identity. Checked [the question list](https://amj.math.stonybrook.edu/html-articles/Files-2015-2024/23-70/index.html), especially Question 17, and [Villanueva's parameterization method](https://web.mat.upc.edu/jordi.villanueva/publications/param_maps.pdf). The limiting cubic is already in the question list. The parameterization reference treats real analytic maps.
- At 21:28:03–05, ran [verify.py](verify.py) on a remote single CPU with SymPy. The pair of shears, determinant, cubic first integral, chart Jacobian, triangular residual and mean identities passed. For the floor and ceiling candidates at each $1\le k\le100000$ the minimum absolute quadratic norm was 1.
- The written proof uses $m$ steps at scale $P\omega/m$ with lattice period $P$. It checks that the $C^2$ error tends to zero on a fixed smaller strip and that the limiting twist $\omega/P$ stays nonzero. The period argument for the chart and the leftover quadratic mean are explicit. No floating-point near-resonance search or real invariant slice is assumed.
- At 21:31–21:32, a further literature check compared the formulation with [Krikorian, arXiv:2511.01044](https://arxiv.org/abs/2511.01044), distinguishing the fixed conservative polynomial from the attracting-ring result.
