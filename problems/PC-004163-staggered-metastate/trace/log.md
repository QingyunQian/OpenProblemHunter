# PC-4163 · Research log

Selected public records of tool requests, returned excerpts and proof drafts. UTC on 22 December 2026. The timestamps before the first draft describe approximate windows. Unrelated queries, credentials and machine paths omitted. This file is not a full session export.

## 03:16–03:21

Read PC-4163 and the contributions file, then ran gh api search over all issue states for "PC-4163", returning [0]. Opened Read arXiv:2406.13071 and inspected the discussion around pp. 64–65 (search "metasymmetry"). Web search for disordered Pirogov–Sinai and Ding–Zhuang arguments returned arXiv:2507.11445. Read Section 6.2, equations (93)–(94), and Remark 2. The one-site translation in the antiferromagnet is the useful operation. The question excludes internal symmetries. This construction uses the spatial translation group explicitly.

Draft progression. The simplest symmetric random field in staggered variables leaves a statistical spin flip. Bias all physical fields in a positive interval instead. Sweep the filled wrong-sign region one site and use a cyclic permutation on each horizontal run of disorder anchors. This leaves boundary errors at surface order. To include independent interactions on every shape, choose pair tails dominating all larger sets touching each pair, which restores stochastic ordering in staggered variables. Need a uniform ratio bound on permuted partition functions, not merely a concentration estimate for an individual contour.

## 2026-12-22 03:24:49 UTC

Verification checkpoints. The moving set is the set of plus sites inside the filled contour. Its entire nearest-neighbor boundary survives translation, so exactly the outer wall disappears. For a change of one site in the filled set at most three disorder images move. Conditional on all other input bundles the two partition functions have identically distributed arguments. For chaining, bound coarse-label entropy by recording coarse boundary markers along a tour of the connected fine cut. The final dyadic error is O(sqrt(n^{1+1/(d-1)} log(2n))), which is at most surface order. Both parity subsequences use deterministic boundary signs. The perturbation statement is about arbitrarily close pairs across the last coexistence field. It does not assume a discontinuity there.
