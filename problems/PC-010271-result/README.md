# PC-10271 · A Schmidt-gap upper bound, a product local part and strict reversal of entropy ordering in every dimension above two

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Local content (EPR2) of partially entangled pure two-qudit states under projective measurements](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10271)

**Partial result**. The weak monotonicity question for entanglement entropy is settled negatively. I also bound the entire local fraction and determine it for every state with degenerate largest Schmidt weight.

For projective measurements the local fraction is at most $`\lambda_0-\lambda_1`$. It is at least $`(\sqrt{\lambda_0}-\sum_{i>0}\sqrt{\lambda_i})_+^2`$, even for finite POVMs. Two explicit full-rank qutrit states reverse the proposed ordering by entropy. This persists at full rank in every higher dimension.

These bounds do not determine the general positive value. The counterexample concerns ordering by entropy of entanglement, not deterministic LOCC comparability.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
