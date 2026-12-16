# PC-90088 | Computation log

Work on 16 December 2026 UTC, 17 December in China. Linux x86-64, Python 3.12.16, GCC 14.2.0, two OpenMP threads per search. The [activity log](trace/activity.jsonl) records selected steps. Each search's per-system records and summary outputs are archived.

1. Fetched the two Tier 5 matrices and GH-146 support at DistQLDPC commit `fae495bce77d6fff2cbb308aaca0676b45c8e98e`. Derived rank, commutation, local labels, logical tests, translations and the cyclic parametrization. The compact reconstruction regenerated the exact search input.
2. Adapted the PC-90086 matching code to 17 positions, full 153-bit target syndromes and two logical tests. An early development variant using restricted targets failed due to inconsistent bucket width. Corrected that experiment. The package instead uses unrestricted targets and a separate common fingerprint implementation in all stages. The small-support stage credits DelicateNorman's PC-90087 strategy.
3. Designed the cutoff-30 coverage. For ten occupied sites a greedy search for four-site masks found 139, 531 and 39. Both the C++ program and [check.py](check.py) exhaustively test the resulting covering property.
4. Compiled with `g++ -std=c++20 -O3 -march=native -fopenmp`. Completed `high`, `eight` and `small` in approximately 107, 78 and 105 seconds respectively, measured individually and excluding compilation. Each used `OMP_NUM_THREADS=2`. The full searches used the graph derived directly from the original matrices. SHA-256 of both that input and the reconstructed graph is `fe41caca55364d0bf1b0315ba87ecd6b4fc4e8ede3a0b31dae78c431a9620f6d`.
5. Ran `positive` under undefined-behavior sanitization and again with the normal replay command. Both orientations recovered all controls. Ran the quick audit and all 112 transcript rejections. These checks supplement the original C++ searches. A full second run is available via `verify.py`.

The logical exclusion stops at weight 30. No official checker outcome is asserted.
