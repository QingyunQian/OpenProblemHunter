# Development log · PC-91687

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091687/)

A tractable promise subclass touching the exact cap, including spatially inhomogeneous, noncollinear fields. The bound uses integrated field defects relative to a saturation direction.

- 2027-01-01 19:11:29 UTC · Literature search and source inspection
- 2027-01-01 19:17:07 UTC · Literature search and source inspection
- 2027-01-01 19:24:42 UTC · Literature search and source inspection
- 2027-01-01 19:26:33 UTC · Remote CPU check · check.py
- 2027-01-01 19:26:45 UTC · Execution output · python3 check.py
- 2027-01-01 19:28:49 UTC · Manuscript and verification notes
- 2027-01-01 19:30:54 UTC · Prepublication check
- 2027-01-01 19:31:00 UTC · Final scope review

Rebuilt the spin-basis diagonal and hopping matrix independently for every sector through nine sites. Subtracting nearest-neighbor repulsion leaves a minimum at least the Dirichlet free-fermion sum. The recursion and complexity estimates are analytic.

The unrestricted cap-four QMA-hardness question remains open. The aggregate bounds constrain the inputs and do not cover arbitrary directions or all perturbations in a near-saturation ball.

[Detailed session extract](trace/session.md)
