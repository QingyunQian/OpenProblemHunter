# PC-90091 · BB_1080_4 through weight 38

**Partial result.** The fixed code satisfies $40\le d_X=d_Z=d\le48$. This improves the lower bound of [#11113](https://github.com/OpenRSI-Foundation/physics-commons/issues/11113). The earlier work of [Yu and Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/3486) supplies the input convention and upper witnesses.

[Proof](proof.md) · [Full record](result.txt) · [Leaf count audit](closures.txt) · [Work log](log.md) · [Selected dated artifacts](trace/README.md)

## Reproduce on a CPU

Use Linux, Python 3.10 or later, GNU patch and GCC with C++17. Start in this directory. The four files below are pinned by commit and checked against SHA-256 before loading. They contain the matrix audit and the two earlier C++ programs and their transformations. No earlier search files are required.

```sh
set -eu
mkdir -p deps
v3486=https://raw.githubusercontent.com/hmyuuu/OP/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090091-bb1080-4-distance-bound
v11113=https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/5a5fb3ad753d6f0048ee0d43c17daabb2fdb30a7/problems/quantum-information/PC-090091-weight36
curl -fsSL "$v3486/verify_all.py" -o deps/verify_all.py
for f in replay.py patch_reader.py generator.patch
do
    curl -fsSL "$v11113/$f" -o "deps/$f"
done
python3 -IB -Werror replay38.py deps
```

The default mode runs controls only. The full run below also writes 384 bit streams and replays every one. Allow at least 1.4 GB for the trees. Use a fresh output directory. The job count changes concurrency only.

```sh
python3 -IB -Werror replay38.py deps --mode generate --jobs 8 --trees trees38 > reproduced.txt
cmp result.txt reproduced.txt
```

With existing files named `0.bin` through `383.bin` in `cap38`, run the reader directly.

```sh
python3 -IB -Werror replay38.py deps --mode verify --jobs 8 --trees cap38 > checked.txt
cmp result.txt checked.txt
```

[replay38.py](replay38.py) checks both final source digests. The reader gets a deterministic row order, detector labels and the tree decisions. It validates the complete enumeration and proves leaves from the state. It does not take the producer's counts or cut justifications as input. The two programs share the audited instance, the mathematical reductions and the decision format. [result.txt](result.txt) records the hashes and per-part reader counts for the full run. The binary files are regenerable and omitted from Git.

An optional diagnostic regenerates seven parts with an instrumented producer. It compares each file with its recorded digest and checks each extra zero-syndrome visit by elimination. Each `EARLY` line records the two X row indices, the detector label, and the support in order of selection, all zero-based.

```sh
python3 -IB -Werror closures.py deps 7 > extra.txt
cmp closures.txt extra.txt
```

## Scope

The exact distance is open. This is a computer-assisted argument with a separate replay program and no formal verification. The replay program is supplied here by the submitter. The problem has no official checker.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
