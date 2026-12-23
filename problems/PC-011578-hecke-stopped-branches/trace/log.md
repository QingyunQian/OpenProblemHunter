# PC-11578 · Research log

Concise chronological summary of the original Codex run on 22 December 2026 (UTC). The full problem-scoped redacted session record (preserving all genuine tool requests, literature queries/opens, assistant progress updates, proof drafts, and git/issue outputs verbatim, with unrelated problems, provider-encrypted reasoning blobs, credentials, and private host/path details removed) is archived in [`session_trajectory_redacted.jsonl`](session_trajectory_redacted.jsonl).

## 03:59 UTC | Question and search

Read PC-11578 from the current founding file. No matching item in the contribution data. gh api search/issues with the exact PC label across states returned [0]. Web queries "Hecke triangle fractal Weyl bound power saving cusps 2026 spectral gap" and "Hecke triangle groups fractal Weyl bounds power saving cusps". Opened arXiv:1810.04489, Propositions 2.1 and 2.2, formula (3), and the discussion of continuing the transfer operator in §2.3. The available area estimate is O(h^(2−delta)). Checked arXiv:2610.17276 for the scope of the convex co-compact result.

## 04:00 UTC | Draft of the determinant estimate

Fixed-length iteration would permit arbitrarily small cylinders in one step because of the cusp. Instead stop a branch on crossing a derivative threshold or immediately at a large digit. Equal-depth good words have disjoint test disks. The long digit branch uses only a small target interval about zero and all possible prefixes multiply it on the left. This means that the rank cost is paid once. Choose the digit cutoff T^a strictly between T^(1−delta) and T^(1/2). Then choose a length exponent b with b+2a<1. A trace-class determinant factorization will preserve zero multiplicity.

## 2026-12-22 04:01:21 UTC

Cross-check of the continuation. In arXiv:1810.04489 the maps in (3) are ST_w^n and the text after Theorem 1.1 identifies the induced twist for a finite cover. Opened Borthwick–Judge–Perry arXiv:math/0310364. Derive the tail continuation directly by subtracting the value at zero. Its constant coefficient uses periodic matrices and two Hurwitz zeta tails. For the remainder it suffices to control a first derivative on the small disk at zero. Approximate the input on a thin tube about the cusp by normalized Taylor jets. For good branches use the elementary gap in the real interval to get a summable power strictly below one. A larger output tube gives a Hilbert–Schmidt restriction, so the trace norm also gets a power saving.
