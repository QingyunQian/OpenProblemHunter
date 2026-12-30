# PC-7943 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 13:24–13:33 UTC. Read the disk protocol and the numerical and measured panels in Zhao et al. Compared the published tracer distances, fit coefficients and discussion. Set up a dissipative evolution using a circular barrier and rotating rods.
- 2026-12-29 13:34–13:58 UTC. Generated five ensembles. Tested the sensitivity to probe size, central versus disk-wide sampling, rod strength and damping cutoff. The total fields failed to reproduce the positive L plateau. Retained the failed comparison and separated current components.
- 2026-12-29 13:56–14:01 UTC. Reconstructed the velocity from phase winding and image vortices. Saved per-state moment summaries, phase maps reduced to signed windings, and hashes of all 68 final wavefunctions. Tested unbounded-plane, sign-permutation and product-marginal controls.
- 2026-12-29 14:02–14:07 UTC. Regenerated seed zero for each of the five cases with the consolidated simulator. All five fields matched their stored values exactly. Added paired-seed resampling, an independent calculation at fresh chords and the diagnostic for windings between the endpoints.
- Tue Dec 29 14:07:25 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).
- 14:12 UTC. Independently evolved all 68 fields from initialization using the consolidated simulation script. All arrays agreed exactly. A fresh reduction also matched all winding positions and stored moments.
- 14:17 UTC. Varied the potential increment at fixed mixed moments and computed all six longitudinal sign changes from the fourth cumulant polynomials. This additional test used GPT-6 and remote CPU numerical algebra.

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

The winding reconstruction gives a positive longitudinal component for the sampled ensembles. Full density-weighted fields give negative longitudinal excess in all five ensembles. The observed plateau and second moments are not reproduced. For the paired estimate H = 0.262 the 95% bootstrap interval is [−0.016, 0.590]. In the cutoff ensemble H = 0.065 and the longitudinal excess falls from 0.47 to 0.33. These data do not establish a robust winding contrast.

## Second revision · 2026-12-30

The [reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/13796#issuecomment-8211012907) reported two new seed blocks with negative contrasts. Withdrew the mechanistic interpretation across the title, main text, summary and issue. Recomputed all 924 six-pair subsets of the archived ensemble and paired the bootstrap draws for the measured and independent-endpoint contrasts. The remote CPU run gave an interval containing zero for the difference. This revision does not claim a new simulation ensemble.
