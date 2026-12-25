# PC-6488 · Method and checks

Apply 291 catalogue holes with or without antipodal copies on equal-area pixels outside the Galactic band. Compute exact vector loss from conditional Poisson covariance and isotropic leakage. Compare six fits sharing the same mock catalogues per condition. Separate calibration and test samples. Rebuild the optimum via Woodbury, check risks against simulations, vary resolution, and tabulate worst-case single-octupole biases.

Additional analysis treats uncertain powers and single aligned skies. The relative-risk problem reduces to a simplex on 64 vertices, the worst oriented pure octupole to a unit-trace positive semidefinite matrix. Independently check the two resulting optimization bounds in QR coordinates. Use a spherical average of a Poisson moment bound for conservative finite-count coverage. Compare on the original maps and 83,988 additional maps.

[Official snapshot](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/e5196e01eccd5c497b9ec73f8e0fe27a9a554a04/data) · [Dated activity](trace/activity.jsonl)

Developed with Codex. This is one problem from a shared session.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
