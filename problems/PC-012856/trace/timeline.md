# Public research events for PC-12856

This selection records problem-specific events and mathematical drafts. Timestamps mark recording in UTC. Search snippets, account paths, unrelated work and private material are omitted. The submission includes an AI assistance disclosure.

## 2026-12-26 18:27:46 UTC · Literature and scope checkpoint

Search for a continuous family with sparse influences whose derivative is orthogonal to the span of all single-gate contributions. A controlled permutation with a variable phase allows a function-space rank certificate.

Consider the two-sided tangent test extending arXiv:2609.40228. The scope is stronger than excluding unitary gates alone in arXiv:2508.11762.

The [issue search row](search.txt) is from a GitHub GraphQL query for `repo:OpenRSI-Foundation/physics-commons is:issue "PC-12856"` across all states. Columns give the query alias, hit count and any abbreviated titles. The official accepted-solution index was also checked.

## 2026-12-26 18:28:57 UTC · Finite search and reduction

The initial remote search tested the nullity of the forbidden mixed-difference equations against the span of compatible rectangle subspaces. It found a six-control gap (5 vs 3), then five controls, and finally a four-control gap (5 vs 2) for the two disjoint missing control pairs. The four quadratic monomials factor as the product of two XORs. The final certificate below is independent of floating-point ranks.

## 2026-12-26 18:29:36 UTC · Independent integer certificate

Running python3 -B verify.py on a second host tested all 25 Pauli pairs. The only absent edges were (0,1),(1,0),(2,3),(3,2). Across 324 rectangles the block counts at sizes 8,16,32 were 64,228,194. Every block had zero separating sum and the squared norm of the witness was eight.
