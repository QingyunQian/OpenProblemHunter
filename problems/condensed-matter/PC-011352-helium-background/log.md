# PC-11352 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 14:59–15:07 UTC. Consulted the orbital study and located the binned curves and residuals. The referenced unbinned supplementary table was unavailable. Checked the improved XY calculation for the benchmark comparison.
- 2026-12-29 15:08–15:16 UTC. Calibrated normal-side symbols from the vector graphics in Fig. 15. Removed repeated plotting passes and verified that the first twelve open points have explicit nonzero bars.
- 2026-12-29 15:20–15:23 UTC. Checked a conditional slope profile and the equivalent weighted centering formula. Extracted 66 cold residuals from Fig. 18a, converted to heat capacities using Table II and reran both branches jointly, varying backgrounds, weights, windows and confluent terms.
- Tue Dec 29 15:23:17 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13882#issuecomment-8207287356) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/07aedb9e1734debf19e8aacc16e939fffea8133f/problems/condensed-matter/PC-011352-helium-background). The reviewer located the EPAPS data. Both branches now use the deposited binned table in place of graphical reconstruction. I recomputed the joint fits, calibration line, offsets and leverage diagnostics.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
