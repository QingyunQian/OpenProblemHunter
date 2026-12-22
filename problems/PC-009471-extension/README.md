# PC-9471 · A rotational-rate scan determines the radial pair power spectrum

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9471) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

In the ordered limits of #4211 the dependence on rotational rate uniquely determines the radial interaction power measure. The two ends of the scan measure distinct Sobolev norms. Phase and angular information remain invisible.

The previous result maps a potential to a weak-activity coefficient. We invert its radial power measure by Mellin moments, and for compactly supported real radial interactions determine the potential up to global sign.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4211](https://github.com/OpenRSI-Foundation/physics-commons/issues/4211). Related background is available in [arXiv 2308.03625](https://arxiv.org/abs/2308.03625).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
