# PC-3406 · Volterra reduction and error bounds for ground-state decay stable without control

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Non-Markovian quantum feedback stabilization via memory kernels and reduced Markovian embeddings](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3406)

**Partial result**. A reduced observer and a uniform error estimate for a passive single-excitation model. The target is stable without control.

The ground state is exponentially stable with control identically zero under the kernel margin, as well as under any bounded real detuning. Kernel reduction has an explicit time-uniform physical-law error bound.

No pumping or general feedback stabilization theorem is claimed. The initial reservoir is vacuum. The stability result is open-loop.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
