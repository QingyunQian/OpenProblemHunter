# PC-16131 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 around 08:08–08:12 UTC. Reviewed the percolation and facilitation arguments. Set up an elastic-only reversible model, derived two range-uniform bounds and checked their consequences with a symmetry-reduced three-dimensional shell calculation.
- Tue Dec 29 08:12:02 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

The inverse-cube kernel alone does not decide sufficiency. At A = 15 and B = 21 in the first-shell model, reducing the source gap from 16 to 0.1 changes the no-reset spectral weight below 0.1 from zero to 0.5430. Suppression of the tail is conditional on fast sources. No source statistics or amplitude are inferred for a particular liquid.
