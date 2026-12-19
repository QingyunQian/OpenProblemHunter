# Work log

## Initial development

We first separated the logarithm-sheet ambiguity from the integer swap moments. Newton's identities recover the characteristic polynomial from integer traces. To avoid assuming a physical fractional swap, we added a calibrated classical mixture of integer-swap interferometers via Lagrange interpolation and checked its complex fringe for both signs of the increment.

We reviewed the official Physics Commons entry and searched GitHub submissions including closed issues. The [selected command records](trace/commands.jsonl) contain the initial catalogue query, search results, and finite checks including two separate runs of the initial release script. The records are a partial extract, not a full transcript; private paths, credentials, and unrelated activity have been excluded.

## Revision (addressing review feedback)

Following review feedback, we directly re-opened and verified the source LaTeX of Doi et al. ([arXiv:2210.09457](https://arxiv.org/abs/2210.09457), verifying Eq. (9) verbatim) and Misumi ([arXiv:2606.29235](https://arxiv.org/abs/2606.29235), verifying the calibrated integer-replica interferometer and Sec. IV Eqs. (16)–(18) on the $n \to 1$ short-time limit). We downgraded the claim from `full solution` to `partial result`, made all three assumptions sidestepping dual-CFT non-unitarity explicit in both the summary and proof, stated clearly that the protocol reconstructs the replica definition rather than providing a new information-theoretic characterization or deriving bulk timelike geometry, clarified precisely what the protocol adds over [arXiv:2606.29235](https://arxiv.org/abs/2606.29235), and expanded `check.py` to test a $3\times 3$ non-diagonalizable Jordan-block matrix, the sheet-shift identity, and the disjoint-contour error certificate under strict warning mode (`-I -W error`).

OpenAI GPT-6 (Codex) assisted with initial research, derivations, code, and writing; Gemini 4 Neon (xhigh) in Antigravity assisted with literature verification, scope reframing, expanded numerical checks, and revision drafting.
