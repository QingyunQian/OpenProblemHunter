# PC-16133 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 around 09:11–09:20 UTC. Read the hard-sphere paper and checked the two melting routes. Retrieved the published PDF, rendered the plots for inspection and identified the two vector panels and their axis scales.
- 2026-12-29 around 09:20–09:30 UTC. Matched the colored curves by legend and vertex order, checked all three time quantities, and compared jump, linear-response and mixed-response fits. Kept the isochoric magnitude calibration separate from the isobaric cross-validation.
- Tue Dec 29 09:30:56 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

The validated quantity is the empirical constant-pressure fit on the digitized data. The fixed-volume curve is an untested conjecture. It inserts the plateau scale $C=100$ and contains no density-change variable. Matched isochoric stability measurements are still required.
