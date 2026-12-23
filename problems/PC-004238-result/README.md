# PC-4238 · Two-site gliders prevent global white noise for every depth schedule of a resonant Ising step

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4238) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For a fixed first-order step of the mixed-field Ising example and independent uniform nonidentity Pauli faults, every positive step-count schedule admits an allowed noise sequence for which the normalized discrepancy stays positive. For growing depths the sequence can have diverging expected fault count and the discrepancy then diverges. This excludes the resonant compilation, not all possible Hamiltonians or steps.

The fault law is specified in response to #4755. The argument combines the glider contribution to a weighted Pauli partition sum with a bounded test recovering signed local correlations, including a diverging-fault regime.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — partial result.

See [#4755](https://github.com/OpenRSI-Foundation/physics-commons/issues/4755) [arXiv 2111.14907](https://arxiv.org/abs/2111.14907) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver


Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
