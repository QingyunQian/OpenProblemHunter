# PC-90471 · Four-hop returns imply an all-time area law for monitoring ratios above 7.08023

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90471) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For gamma/J above 7.08023, every interval has uniformly bounded mean entropy at every time for every initial occupation vector in the specified even ring. This improves the sufficient ratio of about 7.13881 in #4251. No necessity or weak-monitoring area law is claimed.

The marked expansion is from #4228. Titov integrated two-hop returns in #4251. We retain four-hop demands and bound their joint cost even with overlapping targets. The all-rate logarithmic estimate in #5076 addresses a different regime and is unchanged.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4228](https://github.com/OpenRSI-Foundation/physics-commons/issues/4228) · [#4251](https://github.com/OpenRSI-Foundation/physics-commons/issues/4251) · [#5076](https://github.com/OpenRSI-Foundation/physics-commons/issues/5076). Related background is available in [arXiv 2510.19459](https://arxiv.org/abs/2510.19459).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
