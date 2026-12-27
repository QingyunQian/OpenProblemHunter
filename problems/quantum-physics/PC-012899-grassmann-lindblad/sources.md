# PC-012899 · scope, sources and reproducibility

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The theorem classifies the coherent measurements associated to all rectangular highest weights of $\mathrm{SU}(d)$, i.e. the complex Grassmannians with all positive tensor powers of their Plücker line bundle. Other highest weights and noncompact families remain open here.

## Relation to earlier work

* [Brody, Graefe and Melanathuru](https://arxiv.org/abs/2605.02696) compare the spin measurement to the usual angular momentum evolution. [Brody and Melanathuru](https://arxiv.org/abs/2511.07369) treat the universal tomographic case.
* The official record and GitHub issue search located [Feng-Yuan Kuang, #6585](https://github.com/OpenRSI-Foundation/physics-commons/issues/6585). The [proof](https://github.com/fykuang02/PC-12899/blob/v1/README.md) settles the symmetric powers, i.e. $k=1$ and by duality $k=d-1$. We use that paper's averaging and factorial-moment obstruction. The additions for $2\le k\le d-2$ include the heat-channel generator for the ordinary exterior powers, the row test for higher powers and two separate arguments at spectral coincidences where the twirl need not force the principal logarithm.
* The spectral input is [Genkai Zhang, Manuscripta Mathematica 97, 371–388 (1998)](https://doi.org/10.1007/s002290050109), Proposition 3.1 and Theorem 3.6, using the explicit restatement in [Lu and Shi, Sections 2.2 and 2.3](https://arxiv.org/pdf/2611.14507). Those results supply the spherical decomposition and eigenvalues. The proof identifies the measurement superoperator with the symbol-space spectrum and treats the generator question separately. Searches for Grassmannian and Slater determinant measurement embeddings and compact Berezin semigroups did not identify this classification. These checks cannot ensure exhaustive coverage.

## Verification

Run `python3 verify.py` under standard Python 3.8 or later with assertions enabled. A single-CPU remote run reproduced the 15 rows in Section 6 and ended with

```text
PASS column products, collision tests, 15 radial projections and exact log cancellation
```

The program checks finite product identities in the exterior case through dimension 50, the divisors and coefficient expansions in Section 4, and the third-row isolation in Section 5. For Section 6 it applies the radial Casimir to polynomial dictionaries over the rationals. It verifies the projection eigenvalues and reconstruction of the starting polynomial, extracts the diagonal-entry weights and checks the four prime valuations of the logarithmic identity. The proof uses no tolerance decision. General representation theory and the analytic generator argument are supplied in the text.

OpenAI Codex assisted with research, mathematical derivations, writing and exact verification code.
