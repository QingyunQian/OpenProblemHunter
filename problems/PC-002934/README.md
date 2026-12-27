# PC-2934 · A fixed-rate heat bath erases a linear syndrome entropy deficit from a prepared entrance

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2934) · partial result

At a fixed sufficiently low positive temperature, for any fixed observation time $t_0>0$ I construct a polynomially preparable logical-zero entrance with initial syndrome TV distance $1-o(1)$ from Gibbs. Independent unit-rate single-spin X and Z heat baths reach the logical-zero thermal encoding by $t_0$ up to inverse-polynomial trace error. The starting deficit in bits is linear in the number of nonzero X-check columns.

This addresses the choice of an efficiently preparable starting ensemble, using correlated orientation bits. It leaves cooling from the proposed product entrance open. Wang's active sampler is an input to the preparation, so the result is for a specially prepared population law.

The initial discrepancy is in high-order correlations, with thermal data used in the preprocessing. The argument protects the specified classical logical value. It does not address unknown qubits, ground-state initialization or a hot start.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic argument and exact checks. Run `python3 verify.py` with Python 3.10 or newer. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[BDL, arXiv:2605.10943](https://arxiv.org/pdf/2605.10943), Sections 4–5. [X. Wang, Local thermal encoding from an unknown codeword in a recursive three-dimensional quantum memory](https://zenodo.org/records/25305849/files/Wang-P10-Local-Thermal-Encoding.pdf), in particular Sections 3–6, for the history gas, active sampler and bath conventions.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
