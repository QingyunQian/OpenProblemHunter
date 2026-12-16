# PC-90086 | Exact distance of the 540-qubit Tanner code

The answer for `TN_540_4_25to34` is **34**. An X logical of weight 34 is already known from DistQLDPC. The calculation here excludes every nontrivial X and Z operator through weight 33, independently of the reported lower bound of 25. Thus $d_X=34$, $d_Z\ge34$ and $d=34$. The separate value of $d_Z$ remains undetermined.

This package contains a computational proof for expert assessment. A successful local replay is distinct from an official assessment by Physics Commons.

- [Proof, explicit X support and coverage of all cases](proof.md)
- [Matrix reconstruction](graph.py), [small-support schedules](check_small.py) and [large-support schedules](check_high.py)
- [Run log](log.md) and [selected tool activity](trace/activity.jsonl)

## Reproduce offline

Use Python 3.10 or newer and GCC with C++20, OpenMP and unsigned 128-bit integer support. The programs use the standard libraries. They require no network or external matrix files. Run from this folder on Linux.

```sh
sha256sum -c SHA256SUMS
python3 -IS verify.py --quick
python3 -IS audit_transcripts.py
OMP_NUM_THREADS=2 python3 -IS verify.py
```

Only the final command above redoes the complete exclusion. Allow tens of minutes depending on the CPU and thread count. The program reconstructs the inputs, audits all schedules and counters, compiles the five C++ programs in a temporary directory, repeats all searches, compares deterministic output and checks the per-system records for sizes 8 through 11 up to order. Success prints `PASS d_X = 34, d_Z >= 34, d = 34`.

For a shorter check, `--quick` reconstructs the matrices, ranks, commutation, X witness, graph, symmetry, schedules and recorded counters. The negative tests in `audit_transcripts.py` check that the audit rejects missing rows, duplicate rows and changes to numeric results. To repeat a single stage, use `python3 -IS verify.py --only STAGE` with one of the names below.

| Stage | Coverage | Source | Standard output |
|---|---|---|---|
| positive | Packed syndrome tests and a weight-34 control | [positive.cpp](positive.cpp) | [positive.txt](positive.txt) |
| early | Sizes up to 7 | [early.cpp](early.cpp) | [early.txt](early.txt) |
| eight | Size 8 | [eight.cpp](eight.cpp) | [eight.txt](eight.txt) |
| nine | Size 9 | [nine.cpp](nine.cpp) | [nine.txt](nine.txt) |
| high | Sizes 10 and 11 | [high.cpp](high.cpp) | [high.txt](high.txt) |

## Sources and attribution

- Qingyun Qian ([@QingyunQian](https://github.com/QingyunQian), The Hong Kong University of Science and Technology (Guangzhou)) proposed [PC-90086](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90086) in [Physics Commons issue 1161](https://github.com/OpenRSI-Foundation/physics-commons/issues/1161). This submission addresses that same proposal.
- The [X checks](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_540_4_25to34_Hx.txt), [Z checks](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_540_4_25to34_Hz.txt) and [GH-146 upper-bound witness](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_540_4_25to34.X.w34.txt) come from [guluchen/DistQLDPC](https://github.com/guluchen/DistQLDPC/tree/fae495bce77d6fff2cbb308aaca0676b45c8e98e). The frozen commit is `fae495bce77d6fff2cbb308aaca0676b45c8e98e`. We reconstruct the numerical matrices and use the published support indices.
- The graph, elimination and local word routines adapt [Qingyun Qian's PC-90083/90084 implementation](https://github.com/QingyunQian/OpenProblemHunter/tree/48e1f7f1ee46eab564d5111456bece7ab8d4f82a/problems/PC-090083-PC-090084-tanner-distance) and related work on [PC-90085](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90085). See [NOTICE](NOTICE) and [Apache-2.0](LICENSE) for code provenance and terms. Original prose and reports are CC BY 4.0. Upstream materials retain their own terms.
- OpenAI Codex assisted with source checks, algorithm design, code, computation, auditing and writing. This package includes selected public tool outputs and a dated activity log.
