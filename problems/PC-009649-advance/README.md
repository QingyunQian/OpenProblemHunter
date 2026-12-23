# PC-9649 · Strict PPT irreversibility at every fixed interior isotropic fidelity in sufficiently high dimension

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9649) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

In nats, for every fixed 0<F<1 the PPT yield of isotropic states is F ln d − h(F) + O(1/d). The liminf of cost minus yield is at least F ln 2 − [(1+F)ln(1+F)+(1−F)ln(1−F)]/2, strictly positive. We give a finite-dimension test as well. This treats fixed interior fidelities, not just vanishing noise. It does not classify arbitrary states.

The fixed-dimension low-noise result #4221 and the two-qubit circle of #5288 motivate a shrinking arcsine certificate in general dimension. See also #5316. A separate PPT test pins down the yield up to O(1/d). The result covers compact subintervals of the entire open fidelity interval in high dimension.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4221](https://github.com/OpenRSI-Foundation/physics-commons/issues/4221) · [#5288](https://github.com/OpenRSI-Foundation/physics-commons/issues/5288) · [#5316](https://github.com/OpenRSI-Foundation/physics-commons/issues/5316). Related background is available in [arXiv 2610.12454](https://arxiv.org/abs/2610.12454) · [arXiv quant-ph/0008047](https://arxiv.org/abs/quant-ph/0008047).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
