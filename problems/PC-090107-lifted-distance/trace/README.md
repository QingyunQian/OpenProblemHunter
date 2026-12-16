# Computational activity for PC-90107

The [research log](../log.md) records the search, changes of approach, runs and checks in UTC. This directory preserves selected development snapshots and outputs from the original calculation. The index gives actual UTC file modification times from the computation workspace. Those times identify file writes and need not equal command start times. Some jobs overlapped. Only problem-specific artifacts are included. A complete native chat or agent-session export is unavailable here.

## Reading the record

1. The weight-35 control and early X and Z logs (xx, zz, zz1) precede the search for a lighter logical. Early Z work used cutoff 24. Projection and automorphism experiments explored the local constraints and symmetries.
2. The sample runs and experimental four-block sources precede the cutoff-29 stage. The four files left.7, right.7, left.8 and right.8 are cutoff-29 outputs. The separate connected-support search advanced to 30. Its incomplete larger-cutoff attempt is also preserved as large31.txt.
3. The cutoff-31 L7 output ends at index 297. The hit on the following orbit led to the four free masks in recover.py. The algebraic recovery identifies the exterior triples. The positive-control output records the later repeat of that detection, explicitly labeled as a control.
4. The gen30.py edit of the cutoff-31 code specializes the tie and degree schedule. The seven W30 output files include elapsed times from the original runs. For each of L7, R7, L8 and R8, merge its files, sort by integer orbit index and drop the eighth field to obtain the four reference transcripts in the parent directory. The X, connected-support and eight-worker small-side replays are also retained.

Historical source files carry an extra .txt extension to keep them separate from the final executable code. Some early runs were partial. They are not used as evidence for the lower bound. Use the [final proof and instructions](../README.md) for reproduction.

## Files in time order

| UTC on 2026-12-16 | Retained artifact | Bytes |
|---|---|---:|
| 15:29:53 | [witness.log](witness.log) | 394 |
| 15:38:04 | [xx.txt](xx.txt) | 136 |
| 15:39:06 | [zz.txt](zz.txt) | 136 |
| 15:40:10 | [zz1.txt](zz1.txt) | 135 |
| 15:48:37 | [proj.py.txt](proj.py.txt) | 675 |
| 15:51:14 | [aut.py.txt](aut.py.txt) | 1008 |
| 15:53:08 | [sample0.txt](sample0.txt) | 1701 |
| 15:53:40 | [sample1.txt](sample1.txt) | 702 |
| 15:53:45 | [try0.cpp.txt](try0.cpp.txt) | 10328 |
| 15:56:13 | [fast.cpp.txt](fast.cpp.txt) | 14001 |
| 15:58:34 | [bound29.cpp.txt](bound29.cpp.txt) | 13848 |
| 15:58:36 | [W29s9.cpp.txt](W29s9.cpp.txt) | 4668 |
| 15:58:40 | [w29.9.txt](w29.9.txt) | 476 |
| 15:59:54 | [large30.log](large30.log) | 1379 |
| 16:00:04 | [right.7](right.7) | 36454 |
| 16:00:20 | [bound31.cpp.txt](bound31.cpp.txt) | 14905 |
| 16:00:50 | [left.7](left.7) | 38920 |
| 16:00:57 | [L7.txt](L7.txt) | 9278 |
| 16:02:02 | [recover.py.txt](recover.py.txt) | 961 |
| 16:02:35 | [gen30.py.txt](gen30.py.txt) | 1524 |
| 16:02:55 | [large31.txt](large31.txt) | 786 |
| 16:03:47 | [positive.txt](positive.txt) | 391 |
| 16:05:05 | [right.8](right.8) | 38209 |
| 16:05:17 | [W30-R7.txt](W30-R7.txt) | 37063 |
| 16:05:20 | [left.8](left.8) | 40726 |
| 16:05:43 | [xrepeat.err](xrepeat.err) | 357 |
| 16:05:46 | [xrepeat.txt](xrepeat.txt) | 136 |
| 16:06:25 | [W30-L7.txt](W30-L7.txt) | 39955 |
| 16:06:49 | [W30-L8-0.txt](W30-L8-0.txt) | 13743 |
| 16:07:56 | [W30-L8-2.txt](W30-L8-2.txt) | 13711 |
| 16:07:58 | [repeatlarge.err](repeatlarge.err) | 1386 |
| 16:09:07 | [W30-L8-1.txt](W30-L8-1.txt) | 13828 |
| 16:10:26 | [W30-R8-1.txt](W30-R8-1.txt) | 19574 |
| 16:11:57 | [W30-R8-0.txt](W30-R8-0.txt) | 19769 |
| 16:15:06 | [replay-small.log](replay-small.log) | 499 |
