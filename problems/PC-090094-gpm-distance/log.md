# PC-90094 · Work log

Times are approximate, 2026-12-16 UTC.

- 17:33–17:34. After other searches on quasi-cyclic pair-partition codes returned stabilizers or known weights, loaded the [fixed GPM archive](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/gpm_pp_j4_l16_c7c7_seed260824/candidate.npz). Verified its SHA-256 and inspected both check matrices. Each row has weight 16 and each column has weight four. I used the stored physical column order throughout.
- 17:34–17:37. Generated binary row supports and searched random information sets with a two-pair collision procedure. An explicit check against the same-sector row space discards stabilizers. The search first obtained weight 16 at iteration 1,003 against Hx and 11,861 against Hz. Checked the two selected supports independently by Python elimination. Searching did not establish that smaller supports were impossible.
- 17:35–17:39. Developed the first exclusion in parallel with witness discovery. Normalized by translation, filtered candidates using saturated row groups and a bound on remaining incidences, then branched on odd rows. No nonzero word survived through weight 14. Repeated the full searches in the packaged implementation, including positive controls. The two node counts were 216,974,918 and 224,912,556.
- 17:36–17:40. Developed the independent path method. An initial simplification assuming the projection started at girth six failed because the projected graph has 4-cycles. Included 4+10, all triple-cycle cases and every other partition into even cycles of length at least four. Both projected graphs passed. Overlaps of cycles or half paths occurred, so the last two comparisons test actual edge disjointness on every matching key.
- 17:39–17:42. Compared all matrix entries to the archive, validated 38,416 CSS products and two rank increases, and rejected five bad witnesses per sector. Replayed the main proof using the packaged entry point, then ran the second replay. See [the commands and records](trace/events.md).

The requested conclusion concerns a single code. It does not address other seeds or count all minimum logical operators.
