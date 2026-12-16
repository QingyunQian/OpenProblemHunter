# Computational activity for PC-90072

The [research log](../log.md) records the search, changes of approach, runs and checks in UTC. This directory preserves selected development snapshots and outputs from the original calculation. The index gives actual UTC file modification times from the computation workspace. Those times identify file writes and need not equal command start times. Some jobs overlapped. Only problem-specific artifacts are included. A complete native chat or agent-session export is unavailable here.

## Reading the record

1. The initial split-cost estimator and rank study use the pinned H33 arrays. The study enumerates ranks of the restricted systems and tests how cyclic determinants depend on the free pair.
2. The cost table records candidate batch counts before finalizing the schedule. The first makeplan.py worked directly from the pinned JSON, while the release reconstructs those arrays offline.
3. The original classical and heavy search logs record cumulative counts. The positive plan and output show the cutoff-18 test. The independent coverage output and full component replay follow. The historical replay checked the then-current file list. Packaging and these development records were added afterwards.

Historical source files carry an extra .txt extension to keep them separate from the final executable code. Some early runs were partial. They are not used as evidence for the lower bound. Use the [final proof and instructions](../README.md) for reproduction.

## Files in time order

| UTC on 2026-12-16 | Retained artifact | Bytes |
|---|---|---:|
| 15:50:39 | [plan.py.txt](plan.py.txt) | 1278 |
| 15:51:06 | [study.py.txt](study.py.txt) | 1619 |
| 15:51:33 | [costs.py.txt](costs.py.txt) | 1314 |
| 15:51:51 | [costs.out](costs.out) | 1533 |
| 15:52:04 | [makeplan.py.txt](makeplan.py.txt) | 2584 |
| 15:56:00 | [instance_all.txt](instance_all.txt) | 578 |
| 15:56:48 | [classical.log](classical.log) | 2091 |
| 15:57:06 | [heavy.log](heavy.log) | 2069 |
| 15:57:09 | [schedule.txt](schedule.txt) | 38 |
| 15:57:43 | [posplan.txt](posplan.txt) | 172 |
| 15:58:16 | [audit.txt](audit.txt) | 167 |
| 15:58:18 | [positive.txt](positive.txt) | 94 |
| 15:59:10 | [independent.txt](independent.txt) | 618 |
| 15:59:34 | [quick.log](quick.log) | 392 |
| 16:04:57 | [replay-h33.log](replay-h33.log) | 450 |
