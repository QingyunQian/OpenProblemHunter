# PC-90091 · Covering maps and small logical supports of BB_1080_4

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This is a structural partial result for the [frozen code](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90091). The minimum weight of an X or Z logical invariant under some nonidentity translation is exactly **60**. The unrestricted distance remains in $\{42,44,46,48\}$ by [the preceding lower bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/12186) and the weight-48 witness.

Group each half into four-point fibers by the two half-period translations. If all fibers have even occupancy, a nontrivial pure logical weighs at least **52**. Thus candidates of weight 42 require at least 16 oddly occupied fibers, and those of weight 44 or 46 require at least 12. At least two of the three projections defined by the half periods and their sum must be logicals of weight at least 30 in the corresponding 540-qubit quotients.

[Proof and scope](proof.md) · [Run record](record.txt) · [Direct matrix check](audit.txt) · [Work log](log.md) · [Selected event summaries](trace/events.jsonl)

## Reproduction

Run on a remote Linux CPU, in a fresh copy of this directory. Use Python 3.10 or later without optimization, GNU patch and GCC supporting C++17. The check uses assertions in Python and C++. It has no third-party Python dependencies. Obtain the search programs from [the weight-40 package](https://github.com/QingyunQian/OpenProblemHunter/tree/82c8c64119d90718ddf2509c0df681c49d70b762/problems/quantum-information/PC-090091-weight40) and its pinned inputs. The build checks the final C++ source digests.

```sh
set -eu
mkdir deps
u=https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter
v=https://raw.githubusercontent.com/hmyuuu/OP/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090091-bb1080-4-distance-bound
a=$u/5a5fb3ad753d6f0048ee0d43c17daabb2fdb30a7/problems/quantum-information/PC-090091-weight36
b=$u/0d24037e4f82e3000b64e3969050c15e6295fe8d/problems/quantum-information/PC-090091-weight38
c=$u/82c8c64119d90718ddf2509c0df681c49d70b762/problems/quantum-information/PC-090091-weight40
curl -fsSL "$v/verify_all.py" -o deps/verify_all.py
for f in replay.py patch_reader.py generator.patch
do
  curl -fsSL "$a/$f" -o "deps/$f"
done
for f in replay38.py patch38.py active.patch
do
  curl -fsSL "$b/$f" -o "deps/$f"
done
for f in replay40.py patch40.py priorities.patch
do
  curl -fsSL "$c/$f" -o "deps/$f"
done
python3 -B prepare.py deps
python3 -B cover.py
python3 -B quartet.py
python3 -B extra50.py
python3 -B odd.py
python3 -B audit.py
```

The quotient check takes several minutes on one CPU core. The replay command `python3 -B cover.py --existing` uses the locally generated decision files. No original 1,080-qubit decision trees are needed. The new 270-qubit exhaustive search uses a separate implementation in [minimal.cc](minimal.cc).
