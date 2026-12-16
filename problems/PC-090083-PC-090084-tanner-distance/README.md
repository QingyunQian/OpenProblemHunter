# PC-90083 and PC-90084 · Two quantum Tanner codes of distance 29

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

Both instances use the exact binary matrices of [DistQLDPC Tier 5](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/README.md). The reported interval was 25 to 29 in each case. The result concerns physical qubit weight with ideal syndrome measurement.

| Problem | Code | X distance | Z distance | Overall distance |
|---|---|---:|---:|---:|
| [PC-90083](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90083) | [[432,8]] | 29 | 30 | **29** |
| [PC-90084](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90084) | [[468,4]] | 31 | 29 | **29** |

The two weight-29 upper bounds come from the published DistQLDPC witnesses. This work gives the exclusions and two more explicit supports, [432 Z](Z432.txt) and [468 X](X468.txt). A block of nine local parity checks forbids degrees one and two. This limits the number of occupied vertices. The computation enumerates short local words on selected sources, matches their residual syndromes and tests all completions using binary elimination.

[Proof and input links](proof.md) · [Full output](verification_output.txt) · [Research log](log.md) · [Selected activity](trace/session_trajectory_redacted.jsonl)

## Reproduce offline

Run from this folder. All inputs are reconstructed from included integer parameters. No Python packages, network, Julia or GPU are needed for the default run. Python 3.10 or later is required. The full search also needs a C++20 compiler with unsigned 128-bit integers and OpenMP. The tested tools were Python 3.12.3 and GCC 13.3 on 64-bit Linux.

```sh
set -e
python3 -IS verify_all.py --quick
OMP_NUM_THREADS=8 python3 -IS verify_all.py > reproduced.txt
diff -u verification_output.txt reproduced.txt
```

* The quick check uses only Python. It verifies the four witnesses, the checks, the logical tests and the combinatorial coverage conditions. It omits the exhaustive lower-bound search.
* The default run adds the compiled [enumerator](verify.cpp). No floating-point comparison enters the proof. Thread count can be changed. Counters are deterministic.
* Add `--length 432` or `--length 468` for one problem. The outputs concatenate in that order.
* The optional command `python3 -IS verify_all.py --quick --compare-source` fetches the six pinned files to compare the matrix bytes and witness indices directly. It also verifies the upstream file digests. All working files are temporary.
* The supplied verifier is part of the proof. Both Physics Commons entries specify expert review.

## How to read the files

1. [reconstruct.py](reconstruct.py) encodes each instance by cyclic shifts, small binary factors and a permutation of the vertex labels. It includes the two attributed numerical supports from DistQLDPC.
2. [instance.py](instance.py) checks the matrix hashes, builds the logical tests, and exports the two graphs with simultaneous permutations.
3. [audit.py](audit.py) reconstructs every row from the graph. It independently reads the matrices, checks both row spaces and both types of witnesses, and checks the logical quotient and symmetry.
4. [coverage.py](coverage.py) tests degree bounds, label positions and orbit counts. [verify_all.py](verify_all.py) checks the resulting system counts against the full search and requires a next-weight positive control in each sector.
5. The output counts assignments within overlapping branches. It does not enumerate distinct minimum logicals. Each `at_or_below` entry must vanish.

## Sources and credit

- My proposals [#1157](https://github.com/OpenRSI-Foundation/physics-commons/issues/1157) and [#1159](https://github.com/OpenRSI-Foundation/physics-commons/issues/1159) specify the inputs and questions.
- The [DistQLDPC matrix catalog](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/README.md) and [GH-225 reproduction notes](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-225/lb-push/REPRODUCTION.md) document the previous bounds. The original [432 X witness](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_432_8_25to29.X.w29.txt) and [468 Z witness](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_468_4_25to29.Z.w29.txt) are credited to DistQLDPC GH-146.
- The local elimination technique builds on my earlier [PC-90100 solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/1326). These cases use different local matrices, simultaneous cyclic permutations, group sizes and degree bounds.
- OpenAI Codex (GPT-6) assisted with the searches, proof, implementation, testing and writing. The trajectory contains selected redacted activity and outputs, with the limitations described in the log.
- Original text and data are available under CC BY 4.0 and original code under Apache-2.0. The linked upstream materials retain their own terms.
