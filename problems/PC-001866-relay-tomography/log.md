# Work log

## Initial development

We treated the two halves of a symmetric shear cycle as competing writes, splitting the threshold plane into a staircase and obtaining the four-readout rectangular bin inversion and multiamplitude slope-jump formula. We implemented site-level cooperative avalanches, verified exact recovery of all 105 weighted bins, and tested a weakly coupled 8-site signed network under both site update orders.

We reviewed the official Physics Commons entry and searched GitHub submissions including closed issues. The [selected command records](trace/commands.jsonl) contain the initial catalogue query, search results, and finite checks including two separate runs of the initial release script. The records are a partial extract, not a full transcript; private paths, credentials, and unrelated activity have been excluded.

## Revision (addressing review feedback)

Following review feedback, we directly opened and verified the source LaTeX of Lindeman, Jalowiec, and Keim ([arXiv:2306.07177](https://arxiv.org/abs/2306.07177)) along with classical Preisach/Everett/RPM references (Everett 1955, Mayergoyz 1986 PRL, Sethna et al. 1993). We downgraded the claim from `full solution` to `partial result`, acknowledged explicitly that uncoupled cooperative pairs act identically to single Preisach hysterons with thresholds $(h, -d)$ and thus do not supply an interacting-rearrangement mechanism, distinguished precisely what is new (the explicit multiamplitude slope-jump formula and the four-readout symmetric-cycle bin test), reframed the cross-pair result strictly as a small-coupling robustness bound below threshold and avalanche margins, and added both a continuous-density slope-jump check and a genuinely frustrated 2-pair (4-site) counterexample in `proof.md` and `check.py` demonstrating direct return-point-memory violation and a strictly negative four-readout bin mass (`-10 < 0`) under both update orders (`python3 -I -W error check.py`).

OpenAI GPT-6 (Codex) assisted with initial research, derivations, code, and writing; Gemini 4 Neon (xhigh) in Antigravity assisted with literature verification, reframing, the frustrated counterexample, expanded numerical checks, and revision drafting.
