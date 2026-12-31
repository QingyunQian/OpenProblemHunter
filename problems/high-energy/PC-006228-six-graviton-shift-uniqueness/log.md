# Research record for PC-6228

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

The cut analysis started with good-shift orbits on a null three-leg sum. The first test of pair splittings failed the momentum assertion due to the swapped right-hand sides in the second row of the two-spinor solve. The draft and its failure are saved separately. The corrected test checks every moving slope. Further tests isolate the two equal-chirality Risager cases and the complementary branch of the opposite-chirality cut. The distinction between the two branches is needed because a missing generic three-particle pole by itself does not exclude coincident collinear denominators.

* 2026-12-31T06:23:40Z to 2026-12-31T06:23:43Z UTC · [orbit](trajectory/orbit.txt)
* 2026-12-31T06:24:23Z to end unrecorded UTC · [draft](trajectory/draft.txt)
* 2026-12-31T06:25:26Z to 2026-12-31T06:25:30Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T06:28:46Z to 2026-12-31T06:28:46Z UTC · [risager](trajectory/risager.txt)
* 2026-12-31T06:30:58Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006228/)

* [Problem clarification #3621](https://github.com/OpenRSI-Foundation/physics-commons/issues/3621), on tensor locality before helicity substitution.
* [arXiv:1909.02003](https://arxiv.org/pdf/1909.02003) for the asymptotic-constraint program. [Arkani-Hamed and Kaplan](https://arxiv.org/pdf/0801.2385) for the good gravity shifts. [Computing NMHV Gravity Amplitudes at Infinity](https://arxiv.org/pdf/2401.06114), §5 for the NMHV Risager power.
* [arXiv:2412.08713](https://arxiv.org/pdf/2412.08713) and [arXiv:2608.11792](https://arxiv.org/pdf/2608.11792) discuss the distinct MHV numerator problem. No MHV factorization data are used here.

## Scope

This settles the first genuinely NMHV multiplicity in the stated tensor-local space. I do not prove uniqueness at higher multiplicities. The result uses the n = 6, k = 3 falloff in the question and its parity conjugate.
