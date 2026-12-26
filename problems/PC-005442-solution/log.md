# PC-5442 · Method and checks

I compared the vector equations from the position and response integrations with the Schur complement for the isolated eigenmode. The derivative of Gram entropy supplies the dual columns. The conditional covariance term in the Hessian is needed in the mixed problem. I traced the branch starting near the potential maximum, stopping before the fold, and tested the resulting identity against the full polynomial eigenproblem. I used an explicit central-difference Jacobian in the continuation because default differencing in the nonlinear solver was unreliable at zero off-diagonal entries.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/b4f38f02ab72a2f59057f2c90275d6a81bad71fa/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
