# PC-9268 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 16:33 UTC. Extracted eight case-c Fourier starts with their NPY digests. Implemented a restart, tracer advection, a local coherence test and its two threshold controls. Compared the streak conjecture in Kiran et al. with the activity criterion and related structure filtering studies listed in the references.
- 16:35–17:10 UTC. Integrated the eight restarted trajectories, sampling 61 particle records and four spatial records in each. A one-fragment reduction checked the moment code first. The archived starts permit independent regeneration.
- 17:36–17:47 UTC. Reduced all eight restarts to the supplied per-lag sums. The preliminary fits at r = 0.24–0.88 and lag = 0.096–0.256 did not show a joint plateau. Scanned all contiguous four-lag fits of the overall moments and retained both original windows as controls.
- 17:50 UTC. Compared the full and shifted upper ranges. Added unnormalized contributions on a common ESS axis to keep the scale-dependent hit probabilities visible. Checked restart hashes, box means and nested-mask inequalities. Added per-lag extrema to test the bound for all subsets of intense endpoints.
- Tue Dec 29 17:51:21 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14054#issuecomment-8208954132) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/624e87f599e2fdba8340aa22bcc4b74075198bb6/problems/fluid-dynamics/PC-009268-streak-conditioning). Following the review the range extends to half the box, with a separate longitudinal measurement for comparison to Kiran et al. and eight extended tracer continuations.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
