# PC-90596 · Weak-drive current bounds uniform over all spatial weights

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90596) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For each fixed smooth nonconstant potential, the small-force threshold and c in the 0<t≤c/f² bound of #4977 can be chosen simultaneously for every smooth weight. In that same force neighborhood the long-time inequality implies all finite times for all weights, including force- and time-dependent choices. The sign of the unrestricted long-time inequality remains open here.

The thresholds of #4977 were weight dependent. The weak-potential result in #5105 also distinguishes fixed weights. A common dual variable and endpoint coercivity now allow a different smooth weight at every time and force.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4977](https://github.com/OpenRSI-Foundation/physics-commons/issues/4977) · [#5105](https://github.com/OpenRSI-Foundation/physics-commons/issues/5105). Related background is available in [arXiv 1912.01469](https://arxiv.org/abs/1912.01469) · [arXiv 1403.1883](https://arxiv.org/abs/1403.1883) · [arXiv 1208.2150](https://arxiv.org/abs/1208.2150).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
