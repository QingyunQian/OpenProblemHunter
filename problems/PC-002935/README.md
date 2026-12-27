# PC-2935 · Polynomial writing from the BDL ground space with a reversible quasi-local bath

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2935) · partial result

A time-independent Gibbs-reversible Lindblad dissipator prepares the thermal decoder frame from a syndrome-free BDL codeword at sufficiently low fixed positive temperature in time polynomial in size and inverse error. It preserves arbitrary encoded input and reference. The interaction tail is stretched exponential in radius.

Ground-state initialization with quasi-local interactions. The new steps are physical energy-changing partial isometries for history moves and a weighted disagreement metric permitting slow deletion of large components.

Collective moves have unbounded range. A polylogarithmic cutoff suffices to inverse-polynomial error. I do not claim fixed-range single-site thermalization. This construction requires neither PC-2934's prepared entrance nor the active writer during evolution.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic derivation and exact finite gas regression via `python3 verify.py`. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[BDL, arXiv:2605.10943](https://arxiv.org/pdf/2605.10943), Sections 4–5. [X. Wang, Local thermal encoding from an unknown codeword in a recursive three-dimensional quantum memory](https://zenodo.org/records/25305849/files/Wang-P10-Local-Thermal-Encoding.pdf), in particular Sections 3–6, for the history gas, active sampler and bath conventions. [Rapid mixing for Gibbs states within a logical sector](https://arxiv.org/abs/2507.10976) for related quasi-local dynamics under other hypotheses.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
