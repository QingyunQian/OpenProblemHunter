# PC-90568 · A sunflower criterion for commuting monomial reflections in any fixed dimension

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90568) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For all fixed locality and local dimension we give an NP witness for monomial reflections satisfying a finite local order test, with no restriction on the support hypergraph or multiplicities. In particular arbitrary controlled one-site involutions are allowed. The nonmonomial and unrestricted order cases remain open here.

The pair codegree assumption in #4829 is replaced by an order test on local tables. The bound uses a repeated-core permutation argument and applies also to higher local dimensions.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4829](https://github.com/OpenRSI-Foundation/physics-commons/issues/4829). Related background is available in [arXiv 1108.0531](https://arxiv.org/abs/1108.0531).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
