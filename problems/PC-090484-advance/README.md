# PC-90484 · Deficit and nullity of product-ray Werner compressions at arbitrary copy number

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90484) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For a plane through a product ray, the lower bound on the Schur complement is 2^(2−k)/(3k) times the sum of Tr Rᵢ − ‖Rᵢ‖op. We give the converse by a product null vector when all ranks are at most one, compute the full nullity and exhibit a two-copy qutrit cyclic shift outside the coordinate supports of #4327. These refinements leave unrestricted planes open.


## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4327](https://github.com/OpenRSI-Foundation/physics-commons/issues/4327). Related background is available in [arXiv quant-ph/9801069](https://arxiv.org/abs/quant-ph/9801069) · [arXiv quant-ph/9910026](https://arxiv.org/abs/quant-ph/9910026) · [arXiv 2611.34921](https://arxiv.org/abs/2611.34921).

[Wu and Zou, Theorem 7.3 and Lemma 7.4](https://arxiv.org/abs/2608.02647v1) have priority for product-ray exclusion and the switched Schur-complement contraction proof. Their three-copy tensor argument is independent of the number of copies. [Mishra and Senthilkumar, Section 1, Theorem 1 and Corollary 2](https://github.com/anshM123/werner-npt-research/blob/main/support-and-projector-notes/NOTES.md) explicitly give all copies, the normalized spectrum {1, −1/3} and the forward strictness implication from local dimension three. We reproduce those steps to fix conventions. [#4327](https://github.com/OpenRSI-Foundation/physics-commons/issues/4327) concerns separability on admissible coordinate supports. Qingyun Qian also proposed the problem.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
