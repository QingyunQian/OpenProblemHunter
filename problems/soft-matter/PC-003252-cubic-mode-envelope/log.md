# PC-3252 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 15:14 UTC. Consulted the glass model and the reported shape distribution. Compared the directional stability and double-well criteria.
- 2026-12-29 15:43 UTC. Tested quenches and mode searches in the interacting oscillator model.
- 2026-12-29 15:58 UTC. Rechecked the low-stiffness sample with the uniform initialization used in the reference.
- 2026-12-29 16:00 UTC. Regenerated the multiseed survey with a soft-mode cut. Included the analytic sampling model as an independent control.
- Tue Dec 29 16:01:54 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

The definitions permit different edges at the same low-frequency power. The model cores decouple from the host through third order. The illustrative search law assumes a competitor count, score range and sample size. No fit to a measured mode search or explanation for an observed edge near 0.4 in a specific glass is claimed.
