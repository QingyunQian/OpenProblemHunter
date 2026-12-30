# PC-13725 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 around 13:01 UTC. Checked the gating-device probe ID in Supplementary Note 8 and its calibration in Note 1. Compared Figs. 1 and 2 in the optical study.
- 2026-12-29 around 13:09 UTC. Read the nine NV points and uncertainty bars at figure precision. Derived mass-rearrangement bounds and evaluated distinct three-population profiles.
- Supplement PDF SHA-256 954b42882d9a84ead4f2d69d2d9a3422fd411e52750cdd86153bd8ab3128f2e8. Optical preprint SHA-256 8f629eb8f8ea9c37e3d4ebb3d0935c7af66900f77d4b0c06f693362a00fa2f68.
- Tue Dec 29 13:13:42 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

Repeated the verifier on a remote CPU and revised the claim to a partial result. With a uniform 15 nm layer and the stated response kernels, 3% optical quenching by one-sign conversion gives at most 8.14% NV loss. A continuous family of fitted profiles has identical NV output. The illustrative loss-only model fails the implanted optical control. Neither the depth profile nor the dark charge state is determined.
