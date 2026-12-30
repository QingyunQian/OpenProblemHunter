# PC-5438 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 15:12–15:17 UTC. Checked the two simulation protocols, signs, spectral fraction and susceptibility definitions in the posing article, including Figs. 10 and 13.
- 2026-12-29 15:28–15:34 UTC. Worked out the gauge-orbit factorization and the spectral projection law. Compared the fixed-overlap Legendre construction with the two saddle equations and set up the mean-field curvature test.
- 2026-12-29 15:35 UTC. Added checks using exact finite summation, the beta integral, the confluent hypergeometric function and numerical evaluation of the replica-symmetric responses.
- Tue Dec 29 15:35:40 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

Recomputed each susceptibility difference relative to the change along its own temperature curve for 10% and 20% steps. The comparison no longer supports a ranking.
