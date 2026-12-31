# PC-1910 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 15:11 UTC. Located the public 3D JARVIS file via its retrieval module.
* 2026-12-29 15:26–15:29 UTC. Confirmed archive hash, functional, element-count and formula multiplicity support. No test error comparisons were used in choosing the threshold or bins.
* 2026-12-29 15:32 UTC. Fixed the two training prefixes, development quantile, binning, 100 meV/atom tolerance and graph model in the verifier. Started a remote CPU run.
* 2026-12-29 15:37 UTC. Read the coverage, counts and matched errors. Checked the additional intersection across sizes and the challenge about site-energy identifiability.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13890#issuecomment-8207294118) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/ec833355b999802746dd0a14da7a9ca25314a3e7/problems/materials/PC-001910-matched-coverage). The reviewer identified threshold and model dependence. I add a stronger trained pair representation, same-split composition control, sharp finite-support oracle limits, development errors at both sizes and all six threshold choices.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13890#issuecomment-8233765660) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/80571a7c380d3924a29d6ae0509dd5d4c611e468/problems/materials/PC-001910-matched-coverage). Following the reviewer I replace the inaccurate pair model with a learned local model. The matched contrast weights each formula equally. This revision keeps the split and coverage statistic fixed.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
