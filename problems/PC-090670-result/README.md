# PC-90670 · A logarithmic correction to Werner entanglement of purification at the Bell endpoint

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The complete one-copy entanglement-of-purification function of two-qubit Werner states](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90670)

**Partial result**. One-copy von Neumann problem as $`f\uparrow1`$. The estimate is global over complex purifications of arbitrary finite dimension.

With $`p=(4f-1)/3`$ and $`h=1-p`$, the optimum in bits is $`H_2(1/(1+p))- (1+o(1))h^4/(32\ln(2)\ln(1/h))`$. The first term is the exact Schmidt-rank-two optimum near the endpoint. A third Schmidt amplitude is strictly beneficial and the leading correction is sharp.

This determines an asymptotic expansion in the unresolved region and rules out analytic continuation through the Bell endpoint. It does not determine the full function or classify its interior transitions.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
