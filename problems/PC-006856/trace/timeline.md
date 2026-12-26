# Public research events for PC-6856

This selection records problem-specific events and mathematical drafts. Timestamps mark recording in UTC. Search snippets, account paths, unrelated work and private material are omitted. The submission includes an AI assistance disclosure.

## 2026-12-26 18:04:45 UTC · Literature and scope checkpoint

A binary string can be put into the length with an exponential slowdown. A bounded-error exponential time separation can pay for the slowdown. The chain still needs its own reversible length counter.

Searched for later work on the translation invariant Lindbladian problem and unary simulation. Read the circuit-to-steady-state reduction in the problem references.

The [issue search row](search.txt) is from a GitHub GraphQL query for `repo:OpenRSI-Foundation/physics-commons is:issue "PC-6856"` across all states. Columns give the query alias, hit count and any abbreviated titles. The official accepted-solution index was also checked.

## 2026-12-26 18:06:42 UTC · Choice of dynamics

Used the marker observation in footnote 3 of arXiv:2612.05978. Its circuit model uses qubits initialized in zero. To avoid assuming that a single repeated two-qubit unitary performs universal computation, use an irreversible sweeping controller directly as local jumps. A unary odometer forces periodic refresh from arbitrary initial data and a continuous-time cycle mixes its phase.

## 2026-12-26 18:08:29 UTC · Review before filing

Conditional on the stated non-translation-invariant complexity assumption. As usual for a bond-only generator, sizes start at n=2. If n=1 is literally required the empty sum cannot have a unique state in nontrivial dimension.

18:04–18:08 UTC. Checked the qubit input restriction of the earlier circuit reduction. Chose a direct irreversible tape construction and tested invalid head strings, the zero counter, marker controls and finite-time mixing.
