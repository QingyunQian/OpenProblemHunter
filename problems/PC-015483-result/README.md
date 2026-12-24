# PC-15483 · An aligned depth-two circuit beats both guarantees on a cubic graph family

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Finite-depth guarantees for warm-started Max-Cut QAOA with aligned mixers](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15483)

**Partial result**. An explicit promise-family construction (unweighted cubic graphs of girth at least `12` that are bipartite after deleting the greedy distance-seven packing), with a classical random-fill cut, fixed tilt, and fixed angles. This does not resolve the unrestricted cubic family.

Uniformly over the promise family the expected approximation ratio improves on the specified random-fill generating algorithm by at least $`1/1900000`$. That classical comparator is intentionally weaker than a classical majority fill, and on this promise family beating standard depth-two QAOA already follows from the classical bound $`21/22 > 9/10`$.

The comparator is the specified classical algorithm including its final random fill. A classical majority fill could do better. The circuit has no claimed advantage over the best classical method or over all initializations. The theorem compares the two guarantees in the question only.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
