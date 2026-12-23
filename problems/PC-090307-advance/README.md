# PC-90307 · An exact exclusion exponent under coupled coverage across several qubit sectors

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90307) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

We give a fixed-dimensional min-max sufficient condition for an exact exclusion exponent on arbitrary finite direct sums of qubit and scalar sectors. It can use correlated orientations across sectors without Cartesian products of the input labels. An explicit four-dimensional example has a noncentral optimizer. The general exponent remains open.

Qingyun Qian proposed the problem. We use the flag and Schur methods of Zhang and Cui in #3076 and the noncentral comparison of #4001. The orientation test couples multiple sectors and need not contain all Cartesian combinations. An explicit four-dimensional example uses just eight paired directions per group.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#3076](https://github.com/OpenRSI-Foundation/physics-commons/issues/3076) · [#4001](https://github.com/OpenRSI-Foundation/physics-commons/issues/4001). Related background is available in [arXiv 2309.03723](https://arxiv.org/abs/2309.03723).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
