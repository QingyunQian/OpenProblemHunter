# PC-90087 | Exact Distance $d = 37$ of the `[[576, 2]]` Quantum Tanner Code `TN_576_2`

**Result:** For the frozen DistQLDPC Tier-5 matrix pair `TN_576_2_26to37` (`n = 576, k = 2`, `rank(Hx) = rank(Hz) = 287`), **$d_X = 37$**, **$d_Z \ge 37$**, and therefore **$d = 37$**.

This directory contains a self-contained first-principles reconstruction, degree/orbit coverage proof, bidirectional exact C++20/OpenMP search across `101,122,058,272` affine assignments (`s = 4..12`, `X` and `Z`, `L` and `R`), positive boundary + UBSan control, negative transcript mutation audit, and [`proof.md`](proof.md). It was developed independently to solve PC-90087 and cross-validates Physics Commons submission [#1717](https://github.com/OpenRSI-Foundation/physics-commons/issues/1717).

## Files

- [`proof.md`](proof.md) — Complete mathematical & computational proof (`d_X = 37, d_Z >= 37, d = 37`).
- [`graph.py`](graph.py) — Offline reconstruction of $H_X, H_Z$ from $\mathbb{Z}_{16}$ cycle & local `[6,3,3] x [6,3,3]` labels, exact SHA-256 verification against DistQLDPC `fae495bce77d6fff2cbb308aaca0676b45c8e98e`, CSS & quotient tag construction, GH-146 weight-37 witness check, and export of `graph576.txt`.
- [`check_coverage.py`](check_coverage.py) — Independent enumeration of all `144` side-count pairs, `3,299` degree profiles for `s=5..12`, orbit counts (`116` size-4 and size-12 orbits), free-4 nullity distributions, and meet-in-the-middle sweep completeness.
- [`early.cpp`](early.cpp), [`eight.cpp`](eight.cpp), [`nine.cpp`](nine.cpp), [`ten.cpp`](ten.cpp), [`high.cpp`](high.cpp) — Exact C++20/OpenMP solvers covering `s = 4..12` through weight `36` in both sectors and both orientations (`early.txt`, `eight.txt`, `nine.txt`, `ten.txt`, `high.txt`, plus per-orbit logs in `trace/`).
- [`positive.cpp`](positive.cpp) — Exhaustive `1,179,648`-check `U144` bit-shift test and positive `XR` (`F_rep = 402`) boundary control at weight `37` (`positive.txt`, `trace/positive-ub.txt`).
- [`verify.py`](verify.py) — Independent audit & replay harness (`--quick`, `--only <stage>`, or full replay).
- [`audit_transcripts.py`](audit_transcripts.py) — Negative transcript mutation suite rejecting corrupted summary files.
- [`log.md`](log.md) — Chronological development, run, and audit log.
- [`SHA256SUMS`](SHA256SUMS), [`LICENSE`](LICENSE), [`NOTICE`](NOTICE), [`trace/`](trace/) — Integrity manifest, licensing, and redacted execution records.

## Reproduce

```sh
python3 -IS verify.py --quick
python3 -IS audit_transcripts.py
python3 -IS verify.py --only positive
# Optional full C++20/OpenMP replay on a multi-core Linux host:
OMP_NUM_THREADS=16 python3 -IS verify.py
```
