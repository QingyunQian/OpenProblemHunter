# PC-2353 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 15:21, checked the original [mixed-scale inputs](https://arxiv.org/pdf/2606.10060). The design used known approximate common-scale hierarchy information to choose discrete powers and projector sizes. No blind model-selection claim is made.
- By 15:40, consulted the [CKM](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-ckm-matrix.pdf) and [strong coupling](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-qcd.pdf) reviews, [CRunDec](https://arxiv.org/pdf/1703.03751) and its [Python package](https://pypi.org/project/rundec/). Installed rundec 0.7 privately on the remote CPU host after a package-transfer retry.
- 15:40:46, one-thread Python 3.12 run with the global CKM value gave 0.661580 and 0.673965. Charm was high by 2.06%.
- By 15:42, checked the kaon-specific average, retaining the global fit as a sensitivity test. Added a mass-ratio test outside the tuples and compared with [lattice light-quark data](https://arxiv.org/pdf/1802.04248).
- 15:42:30, repeated the remote calculation using the direct kaon input. Model values 0.6622242, 0.6735217. The common-scale shifts were 0.0574233 and 0.0227140. The reference input check reproduced 0.6627294 and 0.6748018. The model charm residual remains visible in the report.

## Revision · 2026-12-30

Repeated the verifier on a remote CPU and revised the claim to a partial result. With a postulated top-scale mass texture, five-loop running and four-loop matching give mixed-scale ratios 0.662224 and 0.673522, compared with 0.719648 and 0.696236 at the top scale. The hierarchy informed the texture choice. No field or symmetry assignment fixing its integer factors and powers or forbidding other terms has been established.
