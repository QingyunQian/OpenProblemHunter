# PC-6540 · Transporting the restricted path measure for nonlinear response with moving trial nodes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Formulation of virtual-perturbation density-response reweighting estimators in fixed-node restricted path integral Monte Carlo](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6540)

**Full solution**. A zero-field estimator with the reach contribution, arbitrary finite response orders, and a comparison to independently restricted field-on simulations. I state the support conditions and give a continuum bridge transport for the example.

The sampling weight includes both the deformation of the full action and the Jacobian. In a two-fermion test the change to the linear coefficient relative to freezing the reach is −0.05634 with batch standard error 0.00827. The reweighted and independent symmetric quadratic differences at step 0.08 are −0.993(108) and −0.978(23).

The tests compare the same discretized restricted ensembles. They are not continuum electron-gas data. A smooth transport requires regularity of the chosen trial reach. No assertion of small variance in a many-particle thermodynamic limit is intended.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
