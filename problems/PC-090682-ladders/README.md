# PC-90682 · Complete phase separation at J/t at least 6.05 via a depleted-lattice certificate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the two-dimensional t–J model phase separate at every J/t? Settle the Emery–Kivelson–Lin conjecture](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90682)

**Partial result**. Milestone 1. Improve the large-exchange sufficient condition on the square lattice. Small exchange and the proposed threshold near 3.44 remain open.

Using the variational energy bound in Eq. (25) of arXiv:2611.03241, I prove $`\delta_{\rm ps}=1`$ for $`J/t\ge6.05`$. Without that external numerical bound the included integer certificates alone give $`J/t\ge7.45`$. Both bounds give an order-length perimeter estimate along tori of side divisible by four.

Both thresholds are sufficient. The code uses integer comparisons, including after truncating trial-vector entries. The external full-plane bound is quoted from the preprint, not recertified by this code.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
