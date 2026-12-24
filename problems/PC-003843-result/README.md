# PC-3843 · Local bang-bang excitation is optimal to every algebraic order at weak fixed-phase drive

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Global steady-state optimality of local bang-bang fixed-phase feedback for continuously monitored qubits](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3843)

**Partial result**. A uniform small-drive theorem for the allowed case of pure heterodyne monitoring, including existence of the bang-bang limiting mean.

At $`\kappa=0`$ and $`a=u_{\max}/\gamma`$ the local value and the supremum both equal $`a^2/(1+2a^2)+O_N(a^N)`$ for every N as a tends to zero. A possible advantage over the local law is smaller than any power. The comparison permits arbitrary adapted bounded drives.

This does not settle exact global optimality. Beyond-all-orders differences at positive drive and the homodyne contribution at positive kappa remain open. Constants depend on the order, so no exponential rate is inferred.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
