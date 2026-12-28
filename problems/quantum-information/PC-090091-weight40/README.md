# PC-90091 · BB_1080_4 through weight 40

**Partial result.** For the [fixed binary code](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90091), $42\le d_X=d_Z=d\le48$. This extends [#12134](https://github.com/OpenRSI-Foundation/physics-commons/issues/12134) by excluding weight 40. The input audit and upper witnesses come from [Yu and Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/3486).

[Proof and totals](proof.md) · [All 1,536 digests and reader records](result.txt) · [Closure diagnostic](closures.txt) · [Work log](log.md) · [Selected dated records](trace/README.md)

## Reproduce on a CPU

Use Linux, Python 3.10 or later, GNU patch and GCC with C++17. Start in this directory. Seven small source files from the previous three submissions are needed in one folder. The drivers check SHA-256 hashes before using them. No previous search files are required.

```sh
set -eu
mkdir -p deps
v3486=https://raw.githubusercontent.com/hmyuuu/OP/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090091-bb1080-4-distance-bound
v11113=https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/5a5fb3ad753d6f0048ee0d43c17daabb2fdb30a7/problems/quantum-information/PC-090091-weight36
v12134=https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/0d24037e4f82e3000b64e3969050c15e6295fe8d/problems/quantum-information/PC-090091-weight38
curl -fsSL "$v3486/verify_all.py" -o deps/verify_all.py
for f in replay.py patch_reader.py generator.patch
do
    curl -fsSL "$v11113/$f" -o "deps/$f"
done
for f in replay38.py patch38.py active.patch
do
    curl -fsSL "$v12134/$f" -o "deps/$f"
done
python3 -IB -Werror replay40.py deps
```

The default mode runs short controls only. To reproduce the full result, allow at least 5.3 GB for bit streams, use a fresh output directory and allow substantial CPU time. The recorded run generated 5,207,165,454 bytes. The job count affects concurrency only.

```sh
python3 -IB -Werror replay40.py deps --mode generate --jobs 8 --trees trees40 > reproduced.txt
cmp result.txt reproduced.txt
```

To replay existing files named `0.bin` through `1535.bin` in a folder such as `cap40`, run the reader without regenerating the files.

```sh
python3 -IB -Werror replay40.py deps --mode verify --jobs 8 --trees cap40 > checked.txt
cmp result.txt checked.txt
```

Both modes accept `--first I --stop J` for an interval of parts $[I,J)$. For example, use `--first 10 --stop 11` for part 10. A proper subset produces only a partial record. To verify a distributed generation, gather all the trees in one directory and use the full verification command.

[replay40.py](replay40.py) checks the final C++ source hashes. The [producer patch](priorities.patch) and [separate reader changes](patch40.py) implement the priority-dependent bound in the proof. The two programs share the audited input, mathematical reductions and decision format. The reader takes no counts or leaf explanations from the producer. It reconstructs a split or verifies a reason to stop at each node. The binary streams are reproducible from these sources and are omitted from Git.

## Checking the count of closed supports

An optional [diagnostic](closures.py) instruments the producer for every part where the reader encounters a closed support. It checks regenerated files against the reader digests and tests **every** such support by binary elimination. An `EARLY` line gives two X-row indices, a detector label and a support in selection order. A `CLOSED` line gives the label and support. All indices are zero-based. This diagnostic reruns a subset of the search and takes substantial CPU time.

```sh
python3 -IB -Werror closures.py deps 8 > extra.txt
cmp closures.txt extra.txt
```

## A short independent check of the closed supports

[basis.py](basis.py) reads the original dense matrix files and the GH-146 witness, checks their digests, the ranks, duality and both weight-48 logicals. It then expresses each reported closed support as a sum of X rows and verifies the sum directly. It uses only the Python standard library. The saved [row sums](decompositions.txt) use the part number and zero-based visit index within that part in [closures.txt](closures.txt). These are visits to closed leaves, so the visit index skips other leaves. This check does not establish coverage of the decision tree. That step requires the proof reader above.

```sh
set -eu
mkdir -p frozen
frozen=https://raw.githubusercontent.com/guluchen/DistQLDPC/fae495bce77d6fff2cbb308aaca0676b45c8e98e
for part in Hx Hz
do
    curl -fsSL "$frozen/data/matrices/tier5/BB_1080_4_34to48_${part}.txt" -o "frozen/$part.txt"
done
curl -fsSL "$frozen/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/BB_1080_4_34to48.X.w48.txt" -o frozen/witness.txt
python3 -IB -Werror basis.py frozen > sums.txt
cmp decompositions.txt sums.txt
```

## Scope

The exact integer remains open. This is a computer-assisted proof with a submitter-supplied replay program. There is no official checker for the problem and no formal verification of the implementation.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
