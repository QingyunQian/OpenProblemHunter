# PC-90091 · A certified lower bound of 38

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The frozen bivariate bicycle code $[[1080,4]]$ satisfies
$38\le d_X=d_Z=d\le48$ under ideal syndrome measurement. This is a
partial solution. The new part is a replayed search through weight 36,
using two-row stabilizers and a bound on how many different packed
rows can be served by one repair.

[Proof](proof.md) · [Full reader output](result.txt) · [Small controls](control.txt)
· [Run history](log.md) · [AI assistance](trace/README.md)

## Reproduce on a remote CPU

Use Python 3.10+, a POSIX environment with GNU patch and a C++17 compiler
(GCC was used). Set CXX if necessary. From this directory fetch the
source from [Yu and Qian's earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/3486).
The driver checks its SHA-256 before using it. No earlier certificate
or installed Python packages are required.

```sh
curl -fsSL https://raw.githubusercontent.com/hmyuuu/OP/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090091-bb1080-4-distance-bound/verify_all.py -o verify_all.py
python3 -B replay.py verify_all.py
python3 -B replay.py verify_all.py --mode generate --jobs 6
```

The first invocation runs only the controls. The second runs those
controls, reconstructs the instance, generates all 24 parts in a fresh
directory named trees36, runs the reader on each and checks the common
upper tree. Each job runs one native process at a time. The full
certificates occupy 698,983,245 bytes. The repository contains the
deterministic generators, the independent proof consumer and the
per-part digests and counts. The binary trees are regenerated on demand.
Use a fresh directory name via --trees to repeat generation.

To check saved parts without running the full producer again, point
--trees at the directory containing files 0.bin through 23.bin.

```sh
python3 -B replay.py verify_all.py --mode verify --trees trees36 --jobs 6
```

The default control and the final PASS line have separate meanings.
Only a successful full generation with replay or a successful replay of
all parts certifies the improved lower bound. The manifest identifies
one run and does not decide whether a tree is valid. The approved
matrices, ordering, control dimensions and two compiled source texts
are fixed by [replay.py](replay.py). All arithmetic for the search and
the proof consumer is integral.

## Prior work

* [Proposal #1167](https://github.com/OpenRSI-Foundation/physics-commons/issues/1167)
  fixes the matrix files. [DistQLDPC GH-225](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-225/lb-push/REPRODUCTION.md)
  reports the earlier interval. The weight-48 witness comes from GH-146.
* [Closed #2068](https://github.com/OpenRSI-Foundation/physics-commons/issues/2068)
  includes earlier algebraic and search work.
  [#3486](https://github.com/OpenRSI-Foundation/physics-commons/issues/3486)
  proved the lower bound 36. Its audit, symmetry convention, packing
  argument and separate generator and reader are the basis of this work.
  The two patches require its pinned revision. No credit for those
  earlier contributions is claimed here.
