# PC-90493 · Exact distances of the [[480,15]] magic tricycle code

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

**Result.** The asymmetric distances are **40 and 14** in X and Z order. The CSS distance is 14. [Proof](proof.md) · [Output](check_output.txt) · [Development record](log.md) · [Redacted tool excerpts](trace/events.jsonl)

The new step is exhaustive lower certification in both sectors. Menon et al. reported upper bounds of 48 and 14. The weight-40 layer was already known on QArena. Qingyun Qian also submitted the problem proposal.

## Reproduce

Use Linux with GNU coreutils, Bash, Python 3.10+ with assertions enabled and GCC with libstdc++ and OpenMP. Tested on a remote CPU server with Python 3.12.3 and GCC 13.3.0. No packages, solver downloads, RNG, network or GPU are used by the scripts. Run in a clean copy. Allow 300 MB for regenerated lists and outputs. The full test is a substantial CPU job. Choose JOBS according to available processors.

~~~sh
JOBS=2 bash run.sh quick
JOBS=32 bash run.sh both > actual.txt
diff -u check_output.txt actual.txt
~~~

The quick mode checks the matrices, upper witnesses, positive controls, Z exclusion and X prefix agreement. It only searches X through 22. A full run is required for the theorem. Modes `primary` and `second` each run just one of the two full exclusions in addition to the common checks. Output directories are fresh on each invocation.

* [generate.py](generate.py) creates X and Z input streams from the polynomials. Each starts with row counts for H and S and their two row weights, then all H rows, all S rows and 480 logical labels. The supports in [X.json](X.json) and [Z.json](Z.json) are zero-based.
* [search.cpp](search.cpp) takes a weight cap, a zero-based shard index and a shard count, with an optional output path for the ordered list of six-site prefixes. Index -1 exports only the serial prefix list. A found logical exits with status 2. [controls.py](controls.py) checks that both positive controls return actual logicals.
* [aggregate.py](aggregate.py) validates the primary split. Each line in [shards.txt](shards.txt) gives the shard index, shard count, prefix count, visited nodes, closed nodes and one node count per depth. The manifest is for comparison after recomputation. It cannot replace the search.
* [second.cpp](second.cpp) can be run entirely on its own. It uses no Python, generated matrices or sharding files. A failed stabilizer test at any closed node aborts. [prefixes.cpp](prefixes.cpp) cross-checks the first implementation's prefix export against the second set of jobs.

~~~sh
g++ -std=c++17 -O3 -march=native -fopenmp second.cpp -o second
OMP_NUM_THREADS=32 ./second 38
~~~

## References and credit

- [PC-90493](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90493)
- [Proposal #3718, matrix convention and calibration](https://github.com/OpenRSI-Foundation/physics-commons/issues/3718)
- [Menon et al., Magic tricycles, code and original bounds](https://arxiv.org/abs/2508.10714)
- [QArena lightop, tricycle-480-15, prior weight-40 witness](https://qarena.ai/b/lightop)
- [Lee, QEDist, especially Sections 3 and A on search and pruning](https://arxiv.org/abs/2611.21709)
- [Cheng, Guo and Pan, related distance certification](https://arxiv.org/abs/2611.08247)

OpenAI Codex assisted with research, implementation, verification and writing. Original text and data are under CC BY 4.0 and original code under Apache-2.0.
