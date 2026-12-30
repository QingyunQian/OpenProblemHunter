# PC-1649 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 around 08:18–08:28 UTC. Checked the distinction between bulk and planar spectra against the review and the parallel-plate work. Derived the conditional correlation tests, the optical projection integral and the hidden polar memory example. Evaluated their synthetic spectral and covariance checks.
- Tue Dec 29 08:28:05 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

Repeated the verifier on a remote CPU and revised the claim to a partial result. The independent orientation power and the incremental predictive information give tests of polar and nematic closures at a chosen tolerance. A synthetic example yields the same spectrum with three different allocations of predictive power. The example covariances illustrate possible slopes. The measured spectra, concentration boundaries and gap-height boundaries remain open.
