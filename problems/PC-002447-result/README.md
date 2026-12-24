# PC-2447 · A necessary and sufficient nested-integral test for compact Vlasov equilibria

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Necessary and sufficient microscopic equation-of-state conditions for finite-radius finite-mass Vlasov equilibria](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2447)

**Full solution**. All three isotropic systems, with a separate rest-energy convention and a uniform-on-central-intervals characterization of the profiles giving compact support for every positive central depth.

A strict inequality on an even iterate of explicit quadratures in the microscopic profile is necessary and sufficient. Each positive certificate has finite depth and finite outer radius. In the Einstein case a second strict inequality certifies the absence of an artificial denominator cutoff. The all-depths class is a countable intersection of unions of such tests.

This is an infinite criterion with finite certificates on the compact side, not a terminating binary decision algorithm or an edge-exponent classification. The pair of requirements is finite radius and finite mass together. Finite mass alone is different.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
