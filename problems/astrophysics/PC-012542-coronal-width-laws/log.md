# PC-12542 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 22:57–22:59 UTC. Located and read the two simulation papers. Checked the threshold definition, grid spacings, different sampling cadences and availability of published synthetic distributions.
* 2026-12-29 23:01–23:05 UTC. Inspected the vector histogram on page 10, the legend order, and the labeled tick and bar coordinates in each panel. The two hotter channels use distinct width bins for different grids.
* 2026-12-29 23:07:43 UTC. Parsed 180 bars into integer counts, enforcing axis and spacing checks. Stored derived measurements only.
* 2026-12-29 23:08:58–23:09:01 UTC. Re-extracted the data and calculated interval bounds on means, quantiles, transport distances and scale factors. Checked direct projection at six angles.
* 2026-12-29 23:09:41–23:09:43 UTC. Repeated extraction and verification adding a central 80% rank restriction. The incompatible rescaling requirements persisted in every channel.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14315#issuecomment-8211475368) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/264022089db732764ae8a46efd0591d28604062b/problems/astrophysics/PC-012542-coronal-width-laws). Breu et al. supply the synthetic histograms. Following the review I add a common-parent simulation with grouped sensitivity checks and a bin-robust empirical distance bound, and withdraw any population-scale exclusion.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
