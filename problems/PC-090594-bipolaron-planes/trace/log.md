# PC-90594 · Research log

Concise chronological summary of the original Codex run on 22 December 2026 (UTC). The full problem-scoped redacted session record (preserving all genuine tool requests, literature queries/opens, assistant progress updates, proof drafts, and git/issue outputs verbatim, with unrelated problems, provider-encrypted reasoning blobs, credentials, and private host/path details removed) is archived in [`session_trajectory_redacted.jsonl`](session_trajectory_redacted.jsonl).

## 03:53 UTC | Statement and baseline

- Read the Physics Commons PC-90594 record from data/commons_founding.json. The task accepts either side. The upper side asks for a constant C no larger than 15 with U at least 2C times alpha. The comparison in the question is 25.9 divided by sqrt(2).
- gh api search/issues with all states, query "PC-90594" in the Physics Commons repository, returned only [4194, "Two-sided rigorous bounds on the Coulomb repulsion at which two Fröhlich polarons stop binding"] (problem proposal). No solution for this number in the contribution file.
- Literature queries included "Frank Lieb Seiringer Thomas bipolaron no binding 26.6 explicit" and "phonon Bley no binding bipolaron 25.9". Opened arXiv:1004.4892. The PDF search "Lemma 1" returned §2.1, (2.21), with kernel exp(−|s|)/2 and a sum over both cross terms. Lemma 2, (2.15), gives a short-distance deficit 7 alpha² / 3.

## 03:54 UTC | First proof version

A fixed-gap separation would give a constant cross cost, which cannot be paid by U/r on all far scales. Instead integrate over oriented separating planes. For distances a,b to the two faces use 1/(a+b) at unequal times, bounded by (1/a+1/b)/4. The normalized plane cutoff proportional to ab/r^(5/2) gives a conditional Beta(3,3) variable. The inverse-distance mean is 3/r, the inverse-square mean 15/r². Subtracting the squared normalization gradient changes the total kinetic cost from 30/r² to 35/(2r²).

## 03:55 UTC | Form-domain check

Web open arXiv:2403.12147, first pages on Dirichlet domains and vacuum matrix elements. Work on bounded interior subdomains with a positive distance from the plane first. Verify the ground-energy extraction by positivity and bounded truncations of a positive vacuum test. Use a radial arctangent instead of discrete shells. Keep the factor two for the two electron gradients.

## 2026-12-22 03:55:28 UTC

Final verification. gh api repos/OpenRSI-Foundation/physics-commons/issues/4194/comments records the acceptance as PC-90594. Writing x = alpha r, the cost in units alpha/r is bounded by (7/3) x cos² + 3 sin² + (39/2) sin² / x. Take R² = (39/2)/(7/3). The larger eigenvalue of the resulting two by two form is (3 + sqrt(191))/2. Divide by two for the question's C. A separate elementary relative-coordinate hydrogen estimate gives e_P ≥ −1/8, so the same localization with a 3/4 near cost gives a PT-only improvement. No numerical computation or fitted constants.
