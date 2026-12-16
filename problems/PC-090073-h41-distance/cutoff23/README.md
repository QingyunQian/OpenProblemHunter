# PC-90073 · Exact distance of the H41 lifted product

**$d_X=d_Z=d=24$.** This is a finite computer-assisted proof for a fixed binary CSS code. It optimizes over the entire logical quotient in each sector, with ideal syndrome measurements.

[Proof and both supports](proof.md) · [Mixed-support classification](../spectrum/proof.md) · [Run log](log.md) · [Selected command trace](trace/README.md) · [Proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1141) · [Pinned matrices](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/examples/catalogue/paper/LS-H41-3X8.json)

## Reproducing the argument

Keep this directory and its sibling `spectrum/` together. The older reports, including the one in `spectrum/`, describe what was known at the time of those computations. The proof here uses the mixed-support classification and supersedes the earlier interval.

Use 64-bit Linux, GNU C++20 with unsigned 128-bit integers, Python 3.10 or newer, GNU coreutils and a POSIX shell. Keep assertions enabled. Allow compilation and execution in the temporary directory. The replay uses no network or external Python packages. Run these commands in `cutoff23/`.

```sh
sha256sum -c SHA256SUMS
python3 -IS trace/check.py
python3 -IS verify.py audit
python3 -IS verify.py controls
python3 -IS verify.py alternate --jobs 2
python3 -IS verify.py full --jobs 2
```

- **audit** reconstructs the input, checks the upper witnesses and every free pair, regenerates the schedule, checks its SHA-256 digest, proves coverage of every profile, bounds counters, checks shard boundaries and counts, and exercises eight malformed transcripts. It compares 29 rows to [the alternative run](sample23.txt).
- **controls** also compiles the solver. It checks all 28 free pairs against the earlier cutoff-12 computation and recovers a known weight-24 word up to rotation. [Planted tests](planted.py) work in a temporary directory on separate synthetic matrices. For each free pair, a direct loop checks every relative shift and every free assignment of weight zero or one. It constructs a unique weight-three answer for each of three cases, covering a nonzero residue, a zero residue with nonzero determinant, and an identically zero determinant.
- **alternate** regenerates the 29 sample rows. [sample.py](sample.py) uses a sorted merge, the other degree-20 factor, low pivots, a different fingerprint multiplier and an alternative anchor rule. It shares the schedule, subset generators and some code with the primary search. This cross-check covers the smallest shard of each free pair and an additional query with over one billion entries.
- **full** runs the controls, [quantum reduction](../spectrum/run.sh) and the entire classical exclusion. It compares every regenerated record byte for byte with the archived version. This is the command for repeating the proof. The lighter modes alone cannot certify the lower bound. Allow many CPU hours and roughly 8 GiB of available RAM per concurrent worker, plus headroom. Reduce `--jobs` if necessary.

The input is reconstructed from 24 small polynomials in [instance.py](../spectrum/instance.py). To compare it with a separate copy of the upstream data, run `python3 -BIS /path/to/spectrum/instance.py /path/to/LS-H41-3X8.json` in an empty working directory because it writes two tables. The expected hash appears in [Section 1](proof.md).

## Search and records

[align.cpp](align.cpp) reads a schedule from [replan.py](replan.py), selects a pair of free polynomial coordinates and processes a half-open range of batches. [dispatch.py](dispatch.py) orders the tasks and [collect.py](collect.py) joins per-task rows. A nonzero word in range terminates its worker with exit code 19 and a printed support. Any incomplete task prevents a successful full replay.

Each line of [records23.txt](records23.txt) holds the shard index, two free coordinates, lower and exclusive upper batch indices for the pair, batch count, query count, insertion count, aligned matches, consistent systems and free assignments visited. All indices start at zero. The [audit summary](check23.txt) includes repeated visits and is not a weight enumerator.

Two preliminary runs independently search through weights 21 and 22. [previous.cpp](previous.cpp) uses the first schedule and [fast.cpp](fast.cpp) uses the revised schedule. For either, append `--cutoff 21` or `--cutoff 22` to the audit, controls or full command. Neither preliminary run is needed for the final lower bound.

## Credit

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian). I also proposed this instance. Prepared with OpenAI Codex. The method builds on [H33](https://github.com/OpenRSI-Foundation/physics-commons/issues/1724) and [my earlier H41 computation](https://github.com/QingyunQian/OpenProblemHunter/tree/56665d8a44fb3731d6eb83f2365db317ed7bd2d5/problems/PC-090073-h41-distance).
