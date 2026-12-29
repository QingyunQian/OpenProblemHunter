# PC-16220 · Direct Full-Connection Finite-Edge Holonomies in Lorentzian Effective LQC Perturbations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

- Official problem: https://openrsi.foundation/openrsi-physics/commons/p/PC-016220/
- Solution: `proof.md`
- Symbolic verification suite: `verify.py`
- Recorded verification output: `check.txt`
- Research record: `log.md`

## Overview

We insert finite-edge $\mathrm{SU}(2)$ holonomies of the **full connection** (background plus linear and quadratic perturbations) directly into the Lorentzian gravitational Hamiltonian constraint's own dependence on the connection (Model I: full extrinsic curvature $K^i_a$; Model II: full Ashtekar–Barbero connection $A^i_a = \Gamma^i_a(E) + \gamma K^i_a$; compared with Model III: axis-aligned cubic-lattice holonomies and full-triad $\bar\mu(E) = \lambda(\det E)^{-1/6}$). Expanding consistently through second order—including all second-order holonomy terms $-4\sqrt{p}\,g\,\operatorname{Tr}\widetilde{K}^{(2)}$ multiplying background factors and all spatial-derivative terms from finite edge length $2\mu$—we derive and solve the complete off-shell anomaly-freedom conditions across all four perturbation sectors (scalar, vector, tensor, and Gauss) and obtain the exact reduced scalar and tensor equations of motion.

## How to Reproduce

Run `python3 -B verify.py` using Python 3 with SymPy. All four symbolic suites check the exact 20-field classical GR algebra, the second-order $\mathrm{SU}(2)$ holonomy expansions (Models I–III and $\bar\mu(E)$), the off-shell vector/Gauss/scalar closure (Branches 1 and 2), and the exact reduced scalar Mukhanov–Sasaki and tensor equations.

## Sources and Scope

- De Sousa, Barrau, and Martineau, https://arxiv.org/abs/2409.06441 and https://arxiv.org/abs/2506.14308 (background-only and local full-phase-space counterterm analyses).
- Wu, Bojowald, and Ma, https://arxiv.org/abs/1809.04465 (Euclidean connection-holonomy expansion with spatial derivatives).
- Cailleteau et al., https://arxiv.org/abs/1111.3535 and https://arxiv.org/abs/1206.6736 (Lorentzian deformed-algebra scalar, vector, and tensor constraints).
- Scope: linear cosmological perturbation theory (total order two in constraints); no all-orders nonlinear completion or bounce state-selection rule is assumed.

Text and data CC BY 4.0. Code Apache-2.0.
