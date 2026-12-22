# PC-90427 · Iterated restrictions force a positive excess over check weight eight at half rate

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90427) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For stabilizer codes with distance growing faster than log n, check weight at most eight forces limsup rate below 0.49190. At half rate even a vanishing total excess of check weight over eight per physical qubit is impossible. This strengthens 79/159 in #3988. Arbitrary larger bounded weights remain open.

The two-pass converse assumed a uniform weight cap and linear distance. Iteration gives a stricter rate ceiling, allows superlogarithmic distance, and requires more than 0.079 total excess weight per physical qubit at rate at least one half. Excess counts the sum of the positive parts of generator weights minus eight.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#3988](https://github.com/OpenRSI-Foundation/physics-commons/issues/3988). Related background is available in [arXiv 2601.15446](https://arxiv.org/abs/2601.15446).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
