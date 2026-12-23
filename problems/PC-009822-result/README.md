# PC-9822 · An exact low-expectation logical string using coherent defect transport

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Robust mediator-induced anyon energy barrier for a planar topological code](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9822)

**Partial result**. The expected-energy barrier in condition (2) for stabilizer-mediated planar codes, including bounded-depth dressings and unbounded mediator energy subject to finite string energies.

An exact logical flip can be implemented with maximum excess expectation at most $`\delta+C E/m`$ using $`O(mL)`$ bounded-range gates, for any integer $`m\ge2`$. Here $`\delta`$ is the band width and $`E`$ bounds the energy on the string-prefix spaces. In particular a diverging definite-defect potential need not protect the expectation barrier, even at zero perturbation.

This excludes the specified class for coherent operations. The estimate does not apply if intermediate states must have definite nonzero defect number, or to arbitrary dressed defects with no local endpoint controls.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
