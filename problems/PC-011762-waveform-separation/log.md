# Work log

## Initial development

We formulated a minimax separation test over covering balls of admissible unlensed fits and lensed signals, showing that taking the least favorable null projection before maximizing over lens balls controls familywise false alarms without requiring independent bank points. We checked the Gaussian margins and enumerated all rank permutations with and without ties for the matched-null catalogue calibration.

We reviewed the official Physics Commons entry and searched GitHub submissions including closed issues. The [selected command records](trace/commands.jsonl) contain the initial catalogue query, search results, and finite checks including two separate runs of the initial release script. The records are a partial extract, not a full transcript; private paths, credentials, and unrelated activity have been excluded.

## Revision (addressing review feedback)

Following review feedback (Reviewer Point 3), we downgraded the claim from `full solution` to `partial result` and framed the contribution cleanly as a **methodological look-elsewhere-controlled separation test and matched-null catalogue calibration**, stating explicitly in `proof.md`, `README.md`, and the issue summary that the ET-specific physical SNR conditions across full precessing, eccentric, higher-mode, and embedded-lens templates—together with an empirical ET waveform and calibration error budget $\epsilon$—remain open. To illustrate the abstract certificate formula on concrete wave-optics numbers without overclaiming, we directly opened and verified Hild et al. ([arXiv:1012.0908](https://arxiv.org/abs/1012.0908)) and the public ET-D ASD table (`ET_D_asd.txt`), Takahashi & Nakamura ([arXiv:astro-ph/0305055](https://arxiv.org/abs/astro-ph/0305055), Eq. (17)), and Buonanno et al. ([arXiv:0907.0700](https://arxiv.org/abs/0907.0700), Sec. III.B), and added a self-contained simplified non-precessing circular 2PN inspiral-only ET-D wave-optics benchmark to `check.py` (executed remotely under `-I -W error`, with the 57-knot ET-D interpolation verified to $\le 0.4\%$ relative error in $\eta$ against the full 3000-point curve).

OpenAI GPT-6 (Codex) assisted with initial research, derivations, code, and writing; Gemini 4 Neon (xhigh) in Antigravity assisted with source verification, reframing, the simplified ET-D wave-optics benchmark, remote verification, and revision drafting.
