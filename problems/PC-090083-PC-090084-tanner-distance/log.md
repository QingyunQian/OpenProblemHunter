# Research log for PC-90083 and PC-90084

Qingyun Qian · 16 December 2026 · approximate local times in UTC+08

## 14:09–14:12 · Problem and source checks

I refreshed the Physics Commons founding catalog, contribution list and issue index. I searched both problem numbers and the two matrix names. The exact problem-number queries returned my proposals [#1157](https://github.com/OpenRSI-Foundation/physics-commons/issues/1157) and [#1159](https://github.com/OpenRSI-Foundation/physics-commons/issues/1159). The contribution data had no accepted solution for either. The DistQLDPC archive listed the interval 25 to 29 in both cases. Its files supply the two weight-29 supports. I adapted the local elimination approach from my [PC-90100 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/1326) to the actual binary rows of these two codes.

Each half of a matrix had nine blocks of equal size. Grouping rows with equal index within a block gave 36 incident columns at each vertex. All were distinct and nonzero. Both matrices had to admit the same coordinate permutations. Propagating images along the block permutations produced 12 and 13 simultaneous permutations.

## 14:13–14:25 · First bounds

I verified the fixed files by SHA-256 and tested binary ranks, commutation and the two published supports. A broad pilot enumerated the 432 code through weight 28. A parallel trial for the 468 code had reached only size seven in the first orientation after several minutes on a busy CPU host. I stopped it. The final result uses completed runs.

I then used ordered group matching and a shortcut for buckets carrying a single tag when all homogeneous tags vanished. The two CPU hosts reproduced the **weight-28** exclusion for both codes with 16 and 12 OpenMP threads. One build used C++ library assertions. The output files for each code matched byte for byte. The 28-only program used a smaller cover at sizes eight and nine. Its counters differ from those of the extended program.

## 14:25–14:31 · Opposite-sector supports and the cover

A diagnostic search retaining physical edge indices found a Z support of weight 30 for 432 and an X support of weight 31 for 468. Direct rank checks raised the respective stabilizer ranks to 213 and 233. An enlarged diagnostic run at sizes seven and eight did not improve the weight-31 support.

I discarded an early attempted extension of the 28-only ordering rule. At limit 29 the pattern (3,3,3,3,4,4,4,5) shows that an outside four need not have a smaller label than a free five. The final rule at size eight sorts the outside fours ahead of triples. The only restriction comparing a four to the free labels applies to a four in the second group. This forces exactly six fours and two threes, allowing the three largest four-labels to be free. At size nine, all triples of free labels are allowed.

Both sectors of the 432 problem passed the extended test. For 468 X the new limit of 30 also required a size-ten case. A first version left four sources free at size ten. Some branches were slow. A version leaving just the first three used labels free and combining groups of three and four triples completed this part for both orientations. I stopped the superseded four-source trial.

## 14:32–14:45 · Input reconstruction and controls

I extracted a compact cyclic representation from the columns and regenerated all four text matrices from the parameters in [reconstruct.py](reconstruct.py). An online byte comparison to the pinned matrices passed, as did the comparison of all support indices with both upstream witnesses. A separate parser and elimination checked the matrix rows, the simultaneous permutations, the logical tests and all four witnesses. The position and degree checks were run for each limit.

One intermediate self-test expected a next-weight hit at size six in both orientations. The 468 X support occupies six vertices on the left and five on the right, and the right-source size-six run had zero such hits. I corrected the size-six positive control to the left-source orientation in each sector. Both orientations retain the full exclusion test. The independent upper-bound tests and the aggregate positive control for each sector are also required.

## 14:45 onward · Offline replay and error tests

I ran the standalone driver from temporary directories. A separate test copy rejected a duplicated index in a support, a weight-preserving change with nonzero syndrome, a changed endpoint and a changed matrix serialization. In a temporary C++ source I raised the 432 X exclusion limit to 29 to test a deliberately false claim. The search reported six hits at or below that limit in the size-five left branch and stopped as required.

The complete offline runs used `OMP_NUM_THREADS=8 python3 -IS verify_all.py --length 432` and `OMP_NUM_THREADS=22 python3 -IS verify_all.py --length 468`. Both exited successfully. The first used 141,845 systems per sector. The second used 335,929 X systems and 335,049 Z systems. All four exclusion counts vanished. The four next-weight counts were positive. The resulting distance pairs in X,Z order are (29,30) and (31,29).

## Reproduction

The [README](README.md) gives the exact commands for the included version. [Selected redacted activity](trace/session_trajectory_redacted.jsonl) records diagnostic and verification excerpts. This is a selected record of the research activity. It omits unrelated tasks, account settings, infrastructure identifiers and private details.
