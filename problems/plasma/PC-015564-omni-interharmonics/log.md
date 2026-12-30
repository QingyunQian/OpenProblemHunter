# PC-15564 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 07:34–07:41 UTC. Checked the all-wind question and previous spectra. Opened the NASA OMNI2 archive and GSE column definitions on the remote host. The initial short download timeout was insufficient for annual files.
* 2026-12-29 07:41–08:26 UTC. Retrieved all 28 annual files sequentially, including completion of the first partial transfer. Verified row counts and hourly timestamps. The first four-taper calculation gave a pooled first-gap ratio 0.2134.
* 2026-12-29 08:28 UTC. Reran with a center-only high reference and the discrete spectral-window null. The first-gap ratio became 0.2132. A unit inverse-frequency process gave 1.00326 at that gap.

* 2026-12-29 08:41 UTC. Reran in the optional read-only cache mode. The combined input digest passed and the center-only paired log contrast remained −1.586 in the first gap.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.

## Revision · 2026-12-30

Reran all 28 pinned annual files on remote CPU after extending the Fourier cutoff. The combined digest matched. In hourly OMNI2 for 1998–2025, the first gap has 21.3%, 23.6% or 26.0% of mean fP in reference bands 10–20, 20–40 or 30–60 times the rotation frequency. Each of 14 two-year blocks shows a deficit for each reference. The lowest consecutive low-gap center above 80% of the corresponding reference is 3.61, 2.76 or 2.33 μHz. These are total gap-window powers. Unresolved harmonic wings permit only an upper bound on the underlying continuum.
