# Computational trajectory

The [timeline](timeline.jsonl) combines saved run output with file creation or modification milestones in UTC. The “program” rows preserve timestamps printed by the search itself. For untimed lines such as warnings and checker output, “file mtime” is the last modification time of that file. Rows sharing a second are sorted by filename and line. Keep each file's line numbers for within-run order. Environment paths in warnings have been removed.

- The first scans (hunt logs) used [the initial driver](initial.py) in place of hunt.py. They are included to document discarded, unstable runs. A cost of 1e10 is a rejection marker.
- The safe logs used the rescaled [hunt driver](../search/hunt.py). The glide logs include the perturbation type and trial indices. The four intermediate checker runs have names ending in .txt.out.
- The refine, ext and large logs cover progressively larger patches. The column named “true” in refine is a floating-point comparison against the original configuration. Only the checker and the independent integer calculation certify energies.
- The c and e logs contain the individual final checker and integer results. [Replay](replay.txt) is a later reconstruction of the four selected paths with the same code and machine. See the [work log](../log.md) for commands.

These are computation records extracted from saved outputs. The programs log selected trials and refinements. No complete native Codex session export is included. Some exploratory commands and the initial indexing failure were only recorded in the work log.

## Expanded search and proof checks

The first timeline refers to the first-stage points. Their hashes are in [initial.sha256](initial.sha256). The [second timeline](extended.jsonl) includes original logs from the small trials, larger patches, two-center combination, final certificate runs and checks. Times embedded in program output are retained. Other rows carry the time of the saved file. The [additional replay](expanded-replay.txt) is a separate run of the selected paths. Only the files in submission/ are claimed, and the final machine-readable checker verdict is the last line of [check_output.txt](../check_output.txt).
