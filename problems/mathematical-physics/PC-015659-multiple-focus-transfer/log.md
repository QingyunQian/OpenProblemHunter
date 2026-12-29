# PC-15659 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29, 06:12–06:17 UTC. Reviewed the local and single-pinch results of Vũ Ngọc and the multiple-pinch question in Le Floch's thesis.
- Combined local Fourier factors with regular transport on each connecting cylinder. Checked the compact-shell argument and the distinction between a normalized quasimode on that piece and one escaping to high frequencies.
- Constructed the double-pinch sphere example and the exterior spectral branch. Numerical checks concern the Fourier phase identity only. The determinants, escape polynomial and polar quadratic normal forms are also checked symbolically.
- Tue Dec 29 06:17:57 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).
