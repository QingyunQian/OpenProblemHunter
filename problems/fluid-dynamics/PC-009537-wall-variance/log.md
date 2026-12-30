# PC-9537 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 around 07:42–07:48 UTC. Checked Nagib’s band and the pipe spectral decomposition. Retrieved the three public Lee–Moser channel profiles through the web reader and aligned matching grid rows on a remote CPU. Derived the chord reconstruction and projection bound and tested both against the published fields.
- Tue Dec 29 07:48:10 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

- 2026-12-29 07:54:47 UTC. Added a separate data-directory option. Checked the selected-row digests of the public profiles and reran the same numerical verification with that option.

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

The cached budget starts away from the wall, so a direct wall-start integration is unavailable in these inputs. Used six below-band measurements for the affine constants instead. Repeated the full and thinned-grid tests on the remote CPU. At Reτ ≈ 5186 on 20–45 wall units the refitted log and quarter-power laws have RMS errors 0.01864 and 0.02815. The log slope is −2.896. Integrating individual budget terms with constants fixed only below 20, withholding the tested variance and omitting the viscous term and balance residual, gives −2.889. Holding the turbulent transport fixed above 20 reverses the fitted slope in this diagnostic. A projection bound explains the similar fits over the short interval.
