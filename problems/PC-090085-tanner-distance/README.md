# PC-90085 | Exact distance of the 504-qubit Tanner code

For the supplied `TN_504_2_25to34` matrices, the result is **d = 34**. The DistQLDPC X witness has weight 34. Exhaustive searches exclude every nontrivial X or Z word through weight 33. Thus the individual claims are $d_X=34$ and $d_Z\ge34$. The exact Z distance beyond this cutoff is left open.

This is an offline computational proof prepared for expert assessment. It has no official checking-program verdict. The computation makes no assumption about the previously reported lower bound of 25.

- [Main proof and degree schedules through size eight](proof.md)
- [Cases with nine to eleven occupied sources and positive control](high.md)
- [Matrix and graph reconstruction](graph.py), [small-support checks](check_small.py), [large-support checks](check_high.py)
- [Run log](log.md) and [selected activity record](trace/activity.jsonl)

## Reproduce

Use Python 3.10 or later and GCC with C++20, OpenMP and unsigned 128-bit integer support. No external libraries, downloaded matrices or network calls are required. From this directory run

```sh
python3 -IS verify.py --quick
OMP_NUM_THREADS=2 python3 -IS verify.py
```

The quick audit checks matrix and graph hashes, binary ranks, CSS, the X witness, degree and support schedules, every transcript row and the detailed large-support counters. The second command also compiles and runs all searches in a temporary directory, compares all standard output lines and requires zero nontrivial words through 33. The last line of a full successful run is `PASS d_X = 34, d_Z >= 34, d = 34`. Allow tens of minutes depending on the machine. The programs write timing and progress information to standard error.

To recompute one stage after auditing the saved results, use `python3 -IS verify.py --only STAGE` with a name from the table. A quick audit or a single stage alone does not reproduce the complete exclusion.

| Stage | Coverage | Program | Recorded output |
|---|---|---|---|
| positive | Extra degree-five branch at weight 34 | [positive.cpp](positive.cpp) | [positive.txt](positive.txt) |
| early | Sizes 4, 5, 6 and 7 | [early.cpp](early.cpp) | [early.txt](early.txt) |
| middle | Size 8 | [middle.cpp](middle.cpp) | [middle.txt](middle.txt) |
| nine | Size 9 | [nine.cpp](nine.cpp) | [nine.txt](nine.txt) |
| high | Sizes 10 and 11 | [high.cpp](high.cpp) | [high.txt](high.txt) |

The columns `active_matches` and `assignments` count affine families with a potentially nonzero logical tag and all trials in those families. The exclusion criterion is zero in `at_or_below`. The column `next_weight` is a diagnostic for the visited branches only. It cannot be used to exclude weight 34.

## Sources

- Qingyun Qian proposed [PC-90085](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90085) in [issue 1160](https://github.com/OpenRSI-Foundation/physics-commons/issues/1160).
- Binary [Hx](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_504_2_25to34_Hx.txt) and [Hz](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_504_2_25to34_Hz.txt) from guluchen/DistQLDPC at commit `fae495bce77d6fff2cbb308aaca0676b45c8e98e` define the instance. The [X witness](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_504_2_25to34.X.w34.txt) is credited to the DistQLDPC GH-146 search. The scripts reconstruct numerical check arrays and use the published support indices. Upstream materials retain their original terms.
- Qingyun Qian's [PC-90083 and PC-90084 calculation](https://github.com/QingyunQian/OpenProblemHunter/tree/48e1f7f1ee46eab564d5111456bece7ab8d4f82a/problems/PC-090083-PC-090084-tanner-distance) supplied graph, elimination and local enumeration code under [Apache-2.0](LICENSE). [NOTICE](NOTICE) details the modifications and code provenance.

Development, calculation and documentation used OpenAI Codex, Python 3.12.16 and GCC 14.2.0 with OpenMP. The included activity record is a selection of tool actions and public outputs. No human sign-off is implied.
