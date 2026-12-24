# PC-90073 Certified Run Log (UTC, 2026-12-24)

All calculations ran on 64-bit Linux compute nodes (176 CPU cores, 503 GiB RAM, Ubuntu GNU `g++ 13.3.0`, C++20 with `-O3 -march=native -pthread -D_GLIBCXX_ASSERTIONS`, Python 3.12.3). Private host identifiers, network addresses, usernames, and local paths are omitted.

## Timeline

- **13:10–13:16 UTC — Feasibility check and single-core timing benchmark.**
  - Inspected prior submission `PC-090073-h41-distance/` (`cutoff23/` and `spectrum/`). Audited `align.cpp`, `sample.py`, and `independent.py` line by line: zero bugs or false negatives found in #2043's two-stage Bloom filter, cyclotomic orientation, or lift precomputation.
  - Measured single-core runtimes on representative `plan23.txt` shards:
    - `shard 1901` (`Q=174.8M, C=179.8M, M=1.173M`): `align.cpp` `4.70 s` (`2.65 GiB`), `sample.py` (`std::sort`) `29.92 s` (`2.65 GiB`).
    - `shard 893` (`Q=1,079.5M, C=18.9M, M=759k`): `align.cpp` `10.47 s` (`4.15 GiB`), `sample.py` `87.25 s` (`2.15 GiB`).
    - `shard 1942` (`Q=0.23M, C=297.5M, M=242`): `align.cpp` `3.63 s` (`1.10 GiB`), `sample.py` `22.61 s` (`1.11 GiB`).
    - `shard 6` (`Q=2,272.7M, C=200.0M, M=16.951M`): `align.cpp` `37.24 s` (`5.51 GiB`).
  - OLS fit for `align.cpp`: `8.88 ns/Q`, `12.11 ns/C`, `863.4 ns/M` (max residual `0.04 s`).
  - Discovered `replan.py` at `cap = 2e8` leaves 90 exteriors uncovered at `(0,1)` for `w = 24` (e.g., `00004444`, needing `250,136,900`), while `cap = 2e9` covers 100% of `w <= 24` with `max_half = 9` and `max_coord = 8`, reducing `Q+C` to `4.816T` (`1.97×` cutoff-23) with estimated `102.45B` aligned matches.

- **13:17–13:24 UTC — Implementation, cyclotomic check, controls, and big-shard benchmark.**
  - Verified factorization `(x-1) * m1(x) * m2(x) = x^41 - 1` over GF(2) with `m1 = 0x1b4e5b` and `m2 = 0x17ce7d` both irreducible of degree 20 (Rabin test) and generating `25,575` length-41 cycles each.
  - Built `replan24.py`, `solver_bloom.cpp` (Engine 1: `m1`, descending high pivots, `K=4096` two-stage Bloom filter, largest-block anchor), `solver_radix.cpp` (Engine 2: clean-room zero-Bloom 4-pass 8-bit LSD radix-sort + two-pointer merge, `m2`, ascending low pivots, smallest-block anchor), `dispatch24.py`, `collect24.py`, and `audit24.py`.
  - Generated `plan24.txt` independently on both compute nodes: SHA-256 `5d6445d6c3145c453b03fa2ee46839c445ea81081d05cb904d48b9a704825b26`, `5,346` batches, `2,498` shards, `Q = 2,819,474,008,373`, `C = 1,996,588,475,035`, `Q+C = 4,816,062,483,408`.
  - `audit24.py plan` verified all `1,940,380` admissible profiles (`365,040` at `w=23`, `465,868` at `w=24`), `168,325` unique disjoint splits, and exact `uint64` bound `1,364,094,355,294,333,636 < 2^64`.
  - `audit24.py controls` passed for both engines: cutoff-12 (28 pairs, exact `-40` empty-exterior dedup vs `check12.log`), known weight-24 recovery (exclusion exit code 19 and `--collect` under owner `(1,4)`), 84 planted synthetic tests (`28 × 3`), tie-breaking ownership `(0,1)` vs `(0,2)/(1,2)`, and `max_coord = 8` boundary.
  - Big-shard head-to-head (`shard 51`: `Q=2.273B, C=2.000B, M=169,478,435`, `--threads 8`): `solver_bloom` `63.02 s` (`16.97 GiB`), `solver_radix` `80.18 s` (`16.99 GiB`), identical counts. Adjusted `nt` cap from 8 to 4 for better single-thread-fill utilization.

- **13:25–15:18 UTC — Engine 1 (`solver_bloom`) full execution (2,498/2,498 shards).**
  - Partitioned shards `mod 8`: node B ran sides `5–7/8` (`936` shards, `48` max threads, `220 GiB` budget) and finished in `2,601.0 s` (`0` failures).
  - Node A ran sides `0–4/8` (`1,562` shards, `80` max threads, `340 GiB` budget) and finished in `6,796.6 s` (`0` failures). (A double-`nice` wrapper placed Engine 1 workers on node A at `NI=19` behind `NI=10` sibling jobs; fixed in `dispatch24.py` before launching Engine 2.)
  - Collected and verified all `2,498` shards: `matches = 102,451,921,765`, `consistent = 102,451,921,765`, `assignments = 149,879,713,965`, `owned = 15`, `other = 1`, `zero_ext = 0`, `C_24 = 615`, `8 * C_24 = 4,920` distinct logical classes per sector (span `1,020`).

- **14:10–16:04 UTC — Engine 2 (`solver_radix`, zero-Bloom) full execution (2,498/2,498 shards).**
  - Node B ran sides `5–7/8` (`936` shards, `56` max threads, `260 GiB` budget) in `3,578.9 s`, then sides `0–2/8` (`938` shards, `72` max threads, `260 GiB` budget) in `3,075.4 s`.
  - Node A ran sides `3–4/8` (`624` shards, `72` max threads, `340 GiB` budget) in `2,771.2 s`.
  - Merged all `2,498` shards into `records24_radix.txt` and `c24_orbits.txt`. Both `diff -u records24_bloom.txt records24_radix.txt` and `diff -u` on the orbit files were **empty** (100% bit-for-bit identical).

- **16:05–16:07 UTC — Self-contained verification & cleanup.**
  - Identified unique non-owner hit (`other = 1`) as shard `1494`, pair `(4, 7)`, exterior `(0, 4, 4, 3, 0, 2, 1, 0)` encountering Orbit 15 (canonical owner `(1, 4)`).
  - Ran `python3 -BS verify.py` in a clean remote copy (all 6 stages including `spectrum/run.sh`, 30/30 hashes, dual-engine compilation, controls, `C_24 = 615`, `4,920` classes in both sectors, 3/3 corrupted-transcript rejections): exit code `0`, output saved to `verification_output.txt`.
  - Removed all remote temporary directories after verifying backups and checksums.
