# Public research events for PC-15485

This selection records problem-specific events and mathematical drafts. Timestamps mark recording in UTC. Search snippets, account paths, unrelated work and private material are omitted. The submission includes an AI assistance disclosure.

## 2026-12-26 18:10:21 UTC · Literature and scope checkpoint

Keep the solver workspace along the path. Each history sees a local star with a pass child and a dummy terminal on failure. This keeps the star normalization independent of the unknown pruning probability.

Checked Montanaro's exact branch-and-bound model, backtracking walks and the optimization survey. A reversible additive solver can leave two comparably likely answers straddling the cutoff. Rounding it to a clean Boolean oracle needs a margin.

The [issue search row](search.txt) is from a GitHub GraphQL query for `repo:OpenRSI-Foundation/physics-commons is:issue "PC-15485"` across all states. Columns give the query alias, hit count and any abbreviated titles. The official accepted-solution index was also checked.

## 2026-12-26 18:11:20 UTC · Handling loose decision thresholds

Querying above the optimum can open an arbitrarily large tree. A yes witness has exact eigenphase zero for every walk duration. The no case alone needs a size estimate. If r is the root and a the even star sum, (I−W)a=2r, so the no amplitude telescopes without a spectral-gap assumption.

## 2026-12-26 18:11:33 UTC · Review before filing

Full composition theorem under explicit hypotheses, including fixed branching, a supplied bound on the enlarged tree, reversible access and exact leaf recovery. Speedup depends on that bound and the actual solver costs.

18:10–18:12 UTC. Compared deterministic rounding with coherent branching. Kept all garbage on tree edges. Checked the asymmetric size requirement for binary search and the final path extraction.
