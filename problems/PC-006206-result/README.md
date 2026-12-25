# PC-6206 · Exact qubit bounds, a dimension-six cutoff and a counterexample to real-state attacks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Global optimality of symmetric bounded-fidelity measurement attacks on two-MUB Schmidt-number witnesses in arbitrary dimension](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6206)

**Partial result**. All three fidelity models for qubits. Exact endpoint and failure of Supplemental II.C for independent tests. A certified converging formula at arbitrary dimension for all three models.

At $`\epsilon=1/d`$ independent clicks give $`W_{\max}=32(d-1)^2/d^3`$ for $`2\le d\le6`$. The doubly flat states switch from global maxima to local minima at $`d=7`$. For $`d=3`$ even arbitrary feasible tests with a real local state miss $`128/27`$. The two complete qubit models have identical optima, while the click model has a separate Bloch-axis transition.

Partial. The general formula has an explicit error modulus but is exponentially expensive. I do not classify the optimality regions of II.A and II.B in higher dimensions or give elementary expressions throughout.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
