# Provenance of the computation

This is a redacted export of the computational events recorded live on the remote machine for this run. Each line of run.jsonl gives the UTC start, invocation and captured output, with the end time and exit code when available. Long jobs overlap. The output files redirected by those commands are under ../logs for the retained runs. The source downloads are identified by immutable commits in ../README.md. The run includes the development of the numerical argument.

The stream for worker 3 ended before its final status line. Record 24 keeps the captured output, missing status, and modification time of the last complete block. Its 30 sums and residuals are included in the dimension and thermal checks. Worker 4 continued with the remaining blocks.

The export starts with the model sizing and the CPU port. It includes the failed coordinate check, tests against the earlier executable, corrective recompilation, both GPU pilots, matrix construction, queue logs and the attempts to narrow the interval. The tool record omits private paths, account names, device identifiers, machine status, repeated polling, unrelated work, file-transfer payloads and private session content. It is a record of the research commands and outputs, not a complete native chat export. The team can assess its sufficiency for trajectory review.

## Reading the record

- 02–06 give block sizes, the initial port, a failed consistency assertion and the reproduced small-cluster data.
- 07 fixes the lattice orientation. The first 20-site parent attempt contributes no data. The reversed 18-site calculation from 09 uses unchanged 18-site coordinates. The stale 20-site portion of 09 is excluded.
- 10–15 cover GPU tests, cached projections and the new reversed runs. 17–21 expose a comparison with the old 20-site binary and verify the corrected comparison under a reordering of the momentum representatives. Only the corrected low-spin-count file from 19 is retained for the new physical model.
- 22–24 run the second pilot and the two queues. Jobs use disjoint files with one lock per momentum pair and spin, and share cached real matrices.
- 25–38 and 41–46 record the bounds, independent integer walks, development of the moment method, unsuccessful first bracket test and its refinement. The final submission and verdict are in the parent directory.
- 58–60 test the completed grid. The first 20-site interpolation failed to separate the signs to the required width.
- 63–69 recover the parent spectrum and include the estimate used to choose two exchanges for new direct diagonalizations. The estimate itself is excluded from the solution.
- 72–76 develop and refine the derivative bound and the proof. The computation in 67 completed while these tests were running.
- 83 collects the finished endpoint blocks. Its command uses the packaging script shown in the record. See [verification.txt](../verification.txt) for the detailed replay and [verdict.txt](../verdict.txt) for the official consistency check.
