# Revision record for PC-13888

An initial active-mask error made even one-line controls fail. Correcting the coordinate ray masks restored nonempty sets. Independent determinant tests check the three-line zero-error case. The fourth and fifth rows leave the null threshold essentially unchanged. The sixth, 431 nm, raises it. An alternative coefficient table at 1 eV allows a five-line coupling test. Two exact adjacency algorithms agree.

## Timeline in UTC

- 2026-12-19T19:46:34.963944+00:00 — Source retrieved for PDF text inspection · arXiv:2601.08487v2, 507 nm Table I and model caveats
- 2026-12-19T19:48:54.575986+00:00 — Source retrieved for PDF text inspection · arXiv:2111.01429, 361 nm Table I
- 2026-12-19T19:49:52.447784+00:00 — Source retrieved for PDF text inspection · arXiv:2110.13544, 578 nm Table II
- 2026-12-19T19:51:46.676493+00:00 — Discarded initial clipping attempt with wrong active masks. All outputs invalid.
- 2026-12-19T19:52:08.555064+00:00 — Correct coordinate-ray masks, exploratory display conversion
- 2026-12-19T19:53:16.663751+00:00 — Add electronic boxes, null bisection and determinant checks
- 2026-12-19T20:02:03.996262+00:00 — Source retrieved for PDF text inspection · arXiv:2505.04154, Fig. 3d and Table S7
- 2026-12-19T20:02:24.334912+00:00 — Add 431 nm as sixth line in zero-force test
- 2026-12-19T20:02:51.978438+00:00 — Use the alternative Table S7 coefficient normalization for the five-line fit
- 2026-12-19T20:03:15.718032+00:00 — Add the independent-electronic-error breakdown test
- 2026-12-19T20:04:25+00:00 — Revised proof draft saved
- 2026-12-19T20:06:01.914270+00:00 — python3 check.py
- 2026-12-19T20:06:08.627559+00:00 — python3 check.py --rank

[Structured evidence](events.jsonl) includes saved program versions, outputs and the proof. Dates for downloads, drafts and development runs are the respective file modification times. Earlier versions are snapshots associated with the archived run output, including any superseded attempts. Final replay timestamps were recorded at execution. Source hashes identify the copies inspected. This is a project-specific record, not a full session export. The [initial record](../research.jsonl) is retained separately.
