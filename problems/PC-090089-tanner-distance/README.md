# PC-90089 • Exact distance 28 of the [[648,14]] quantum Tanner code

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90089) · [Proposal #1165](https://github.com/OpenRSI-Foundation/physics-commons/issues/1165) · [Proof](proof.md) · [X run](X.log) · [Z run](Z.log)

For the frozen Tier 5 code TN_648_14_23to28 the result is $d_X\ge28$, $d_Z=28$ and $d=28$. The new result is the lower bound. The [Z witness](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_648_14_23to28.Z.w28.txt) comes from DistQLDPC. All indices refer to the unpermuted input files.

## Reproduce

Use Python 3.10 or later, a C++20 compiler with unsigned 128-bit integers and OpenMP, and a writable temporary directory. The published runs used Python 3.12.3 and GCC 13.3. No Python packages are required. The default command works offline.

```sh
python3 -IS verify_all.py --quick
OMP_NUM_THREADS=8 python3 -IS verify_all.py
```

The quick command checks the matrix hashes, ranks, witness, graph and finite case split. The default command also compiles the verifier and searches both sectors. It is CPU-intensive. To reproduce the two transcripts separately run

```sh
python3 -IS verify_all.py --sector X
python3 -IS verify_all.py --sector Z
```

The script defaults to eight threads. Thread count does not change the totals. Each sector requires eleven rows. Absence of even one orientation invalidates the run. To additionally fetch the pinned files and compare them with the offline data, use `python3 -IS verify_all.py --quick --compare-source`.

## Audit trail

* [reconstruct.py](reconstruct.py) and [instance.py](instance.py) reproduce the frozen data in a temporary directory and encode the syndrome and 14 independent logical tests.
* [audit.py](audit.py) reads the matrices independently and checks the graph, tag rank and Z support.
* [coverage.py](coverage.py) checks the combinatorial reductions. [verify.cpp](verify.cpp) performs the exhaustive enumeration. [verify_all.py](verify_all.py) checks the run structure and branch counts.
* The [log](log.md) and [redacted activity](trace/session_trajectory_redacted.jsonl) record the coverage correction and final runs. The approach extends [the earlier two Tanner instances](../PC-090083-PC-090084-tanner-distance/) without a symmetry reduction.

The numerical support and matrix parameters are attributed in [the proof](proof.md). Original writing is under CC BY 4.0 and original code under Apache-2.0.
