# PC-6977 · No shared XOR facet with one ternary party and two unrestricted parties

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a multipartite XOR game expose a common classical and quantum facet?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6977)

**Partial result**. Three parties with at most three inputs at one site and no bound on the other two input counts, also allowing any number of additional one- or two-input parties.

Every nontrivial classical full-correlation facet in these formats is strictly violated using equatorial qubit measurements on a GHZ state. The ternary step uses the unique dependence of four deterministic response classes. It forces a joint bipartite support graph of incidence rank at most four, on which rigidity excludes even phase-optimal facets.

The unrestricted question remains open here. In particular three parties with at least four inputs each, or four genuinely ternary parties, are not covered. Inputs of zero weight are allowed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
