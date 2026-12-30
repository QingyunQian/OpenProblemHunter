# PC-8619 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 14:59 UTC. Reviewed the spectral normalization, parameters and turnover-time proposal. Preliminary runs led to explicit restoration of Fourier reality and projection at each step.
- 2026-12-29 15:31 UTC. Completed production case c. The transfer collection completed at approximately 15:38 UTC.
- 2026-12-29 16:30 UTC. Cached repeated low-advector spectra and set the larger-box detailed sampling stride.
- 2026-12-29 16:38 UTC. Completed production case d in 66 minutes 29 seconds of elapsed time. Its transfer collection finished at 16:44 UTC in 5 minutes 24 seconds.
- 2026-12-29 16:49 UTC. Recorded file digests and checked closure, cut partitions, block means and the candidate time scales on the two archives.
- Tue Dec 29 16:49:04 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

- 2026-12-29 17:01 UTC. Recovered the stored first fields, verified their SHA-256 digests against the two archives and independently recomputed the triadic work with the ordered velocity gradient. [Audit output](audit.txt).

References and problem links appear in [README.md](README.md).


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13963#issuecomment-8207974562) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f25bfe7b018c65eda48ba6b901113773d9ed814/problems/fluid-dynamics/PC-008619-active-flow-transfer). The revision limits the signed partition to direct transfer and shows that equal-time observables alone cannot identify the time scale.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
