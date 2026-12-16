# Selected computation records

This directory preserves discovery outputs and early schedule estimates. These are edited selections of a longer multi-task run, with file references expressed relative to the packaged code. Full deterministic transcripts for each exclusion, the independent audit, the matrix reconstruction and the positive control are one directory above. No native session export is claimed.

1. Input retrieval used the public GitHub file API for yeon-lee/QEDist at the pinned commit and path in the [work log](../log.md). The returned blob and byte digest are recorded there.
2. In the directory containing [stern.cpp](../stern.cpp) and columns.txt the discovery invocation was `./stern 29 2200000 97`. [discovery.txt](discovery.txt) stores all improvements and [progress.txt](progress.txt) gives periodic iteration counts and process CPU time. A different C++ standard-library shuffle may produce a different trajectory.
3. The preliminary scheduling estimates were obtained with `python3 estimate.py 17 18 19 20` in this directory. These floating-point estimates helped select the cutoff. Only the exact [final schedule](../plan19.txt) enters the proof.
4. `python3 -BIS instance.py /path/to/LS-H41-3X8.json` in the parent directory gave the [matrix comparison](comparison.txt). The offline replay omits the external path and compares compact-array digests.
5. [launch.py](launch.py) was run in the directory of the compiled classical program, with columns.txt and plan19.txt present. [launch-progress.txt](launch-progress.txt) lists each pair, elapsed time and process exit status. The individual pair results are combined by [sum_pairs.py](sum_pairs.py), shown here with the destination updated to the current working directory. [Pair records](pairs.txt) are concatenated in lexicographic order. [run.sh](../run.sh) reproduces the same counters serially.

A further discovery run retained all hits at a tied weight. The [source](further.cpp) was compiled with the same flags, then invoked with arguments 24 235000 12345. The [resulting supports](further.txt) and [progress records](further-progress.txt) supplement the first two runs. The basis validation uses the explicit supports only.

6. A supplemental run used the same compiled discovery code with arguments `29 250000 90073`. It reached weight 24. See [its output](second-discovery.txt) and [progress](second-progress.txt).
