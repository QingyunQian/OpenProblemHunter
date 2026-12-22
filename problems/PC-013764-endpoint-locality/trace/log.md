# PC-13764 · Research log

Selected public records of tool requests, returned excerpts and proof drafts. UTC on 22 December 2026. The timestamps before the first draft describe approximate windows. Unrelated queries, credentials and machine paths omitted. This file is not a full session export.

## 03:12–03:15

Read PC-13764 and the current contribution table. No matching contribution, all-status GitHub search for "PC-13764" returned [0]. Web queries on operator-norm light cones at 2d+1, logarithmic endpoint and critical power-law Lieb–Robinson bounds led to arXiv:2103.15828 and the Frobenius result arXiv:2611.18829. Opened both PDFs. The former, Supplement (S8)–(S10), has a multiplicative scale loss in its iterative velocity. The latter's transition is for another norm.

Target a fixed polylogarithm at the operator-norm endpoint. A cover at every interaction-picture time interval incurs a constant loss every step. Draft alternative: propagate commutators against an arbitrary observable by enlarging the testing ball for q steps without subdividing it. Only the small tail terms need enlarged radii beyond the previous velocity. Charge the polynomial covering factor once per q steps. Test scale ratio i² and q of order i², so a buffer m log L covers all old one-site prefactors.

## 2026-12-22 03:17:25 UTC

Refined scales before proof. Use b_i = ceiling(i² log² i), q_i = ceiling(i log² i), v_i = C i^(3d+4). With cutoff for testing radii q_i log i, the error from new shells is bounded by a constant times (q_i log i)^d b_i^(d+1)/v_i = o(1/i). Compare against a weight with exponent 2 until the radius exceeds that cutoff, then lose one exponential unit and pay a crude constant to the power q_i for any remaining steps. The cover on finishing a regular batch costs exp(O(log i)) amortized over q_i steps. Also opened the background papers arXiv:1910.14477 and 2010.02930.

## 2026-12-22 03:17:54 UTC

Final audit. M in the block commutator recursion scales as L^d/m^(d+1), so over one interval its cost is b^(d+1)/v. The larger radius exit can be charged at exponent 2 before reverting to a crude exponential in q. Rechecked partial intervals: replacing the step count by U+1 in the regular-branch bound avoids any dependence of the inductive polynomial prefactor on the buffer constant. In removing the cutoff the Duhamel cost is t (log i)^d/L, with no volume factor left.
