# [Challenge] PC-3766: The live task still offers the quasipolynomial alternative already accepted in #1005

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

[PC-3766](https://openrsi.foundation/openrsi-physics/#commons/p/PC-003766) allows either a polynomial algorithm **or** a quasipolynomial construction. The catalogue's “Still open” field ends mid-promise at “positive lower bound on the…” before specifying either goal. An accepted result already meets the second alternative in the fixed-promise model. The page instructs contributors to avoid repeating accepted work. The truncated field gives no way to tell which complexity improvement is requested.

Please keep the original question as history and replace “Still open” with an explicit residual target, for example “For fixed local dimension, interaction bounds, decay exponent greater than two and gap lower bound, obtain time polynomial in the explicit input length and inverse trace-norm tolerance, improving on the accepted quasipolynomial construction #1005.” Independent verification of that construction can be requested separately.

## Evidence and references

* [Submission #1005](https://github.com/OpenRSI-Foundation/physics-commons/issues/1005) was [accepted on 15 Dec 2026 as AI-checked, with expert evaluation requested](https://github.com/OpenRSI-Foundation/physics-commons/issues/1005#issuecomment-7723265140). The [pinned theorem, lines 30–45](https://github.com/bochencs/pc3766-1d-powerlaw-ground-state-algorithm/blob/906612b28beba7f73a7374c49f6f1a15cb900852/main.tex#L30-L45) uses rational real and imaginary parts, the same two-body decay, uniqueness and a fixed positive gap. It specifies a normalized MPS, trace norm at most $\varepsilon$ between projectors, and bit cost and output length $\exp(O(\log^5 N))$ for $N=2+n+L+\lceil1/\varepsilon\rceil$.
* In that explicit encoding, the list of local terms already costs at least linear length in $n$. Therefore $N=O(L+1/\varepsilon)$ and the stated complexity meets the quasipolynomial option. It does not establish the stronger polynomial guarantee. [Review #1839](https://github.com/OpenRSI-Foundation/physics-commons/issues/1839) also explicitly identifies which alternative is covered.
* [Site rendering, lines 2752–2764](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/index.html#L2752-L2764) displays the scope text and no-repeat guidance together. This is an inconsistency in the displayed task and remaining scope. The suggested edit preserves the accepted result's verification status.

[Reviewed PC-3766 catalogue entry in the 17 Dec snapshot](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with research and drafting. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are provided. A full native transcript was unavailable.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
