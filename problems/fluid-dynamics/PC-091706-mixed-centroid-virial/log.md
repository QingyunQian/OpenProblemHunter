# Development log · PC-91706

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091706/)

Equal-energy mean speeds without assuming convergence of either speed, for rings satisfying an explicit concentration improvement and a radial support bound. The controlling virial identity is unconditional.

- 2027-01-01 18:37:18 UTC · Literature search and source inspection
- 2027-01-01 19:24:44 UTC · Primary source terms
- 2027-01-01 19:28:20 UTC · Impulse-weighted transport
- 2027-01-01 19:28:20 UTC · Manuscript and verification notes
- 2027-01-01 19:31:00 UTC · Prepublication check
- 2027-01-01 19:31:00 UTC · Final scope review

Checked the energy factor with the 3D volume element, cancellation of the radial and axial kinetic terms, and the half factor in symmetrization. The support assumption is radial only. No long-time interchange of limits or convergence of instantaneous median velocity is used.

I do not derive the improved leakage or radial confinement from the prescribed initial data. A leakage of order exactly 1/|log ε| can affect the order-one correction in these estimates.

[Detailed session extract](trace/session.md)
