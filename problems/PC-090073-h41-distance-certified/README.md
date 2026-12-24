# PC-90073 · Exact Weight-24 Enumerator ($C_{24} = 615$), Logical Class Count ($4{,}920$/sector), and Dual-Engine Proof of $d_X = d_Z = 24$

For the fixed `[[2993, 1025]]` H41 cyclic lifted-product code (`LS-H41-3X8.json`, SHA-256 `2606c1e5011aba024c57aef9c5a29422eb0cd25f32504a41abaa6b664317d910`), this self-contained package resolves the open enumeration question left in [#2043](https://github.com/OpenRSI-Foundation/physics-commons/issues/2043) and independently re-certifies $d_X = d_Z = d = 24$ using **two completely independent C++20 engines**:

- **Exact distance:** $d_X = d_Z = d(C) = 24$ (zero nonzero classical words in $1 \le w \le 23$).
- **Exact classical weight-24 enumerator (new theorem):** $C_{24} = 615 = 41 \times 15$ (the 15 cyclic orbits from [#1740](https://github.com/OpenRSI-Foundation/physics-commons/issues/1740) are **complete**; classical span is $204$ of $\dim C = 205$).
- **Exact minimum-weight logical class count (new theorem):** Exactly $8 C_{24} = 4{,}920$ nonidentity logical classes attain minimum weight $24$ in **each** CSS sector ($X$ and $Z$ separately), each with a unique representative through weight $24$ supported on a single light row, and quotient span $1{,}020$.
- **Bit-for-bit dual-engine agreement:** Across all **2,498 shards / 5,346 batches** (`plan24.txt`, $Q = 2{,}819{,}474{,}008{,}373$, $C = 1{,}996{,}588{,}475{,}035$, $102{,}451{,}921{,}765$ aligned matches, $149{,}879{,}713{,}965$ assignments, `owned=15`, `other=1`), Engine 1 (`solver_bloom.cpp`: $m_1(x)$, descending high-pivot lifts, $K=4096$ two-stage Bloom filter, largest-block anchor) and Engine 2 (`solver_radix.cpp`: clean-room zero-Bloom 4-pass 8-bit LSD radix-sort + two-pointer merge, complementary factor $m_2(x)$, ascending low-pivot lifts, smallest-block anchor) match **bit for bit** (`diff -u` empty on both records and orbits).

## Prior Work Cited

- [#1141](https://github.com/OpenRSI-Foundation/physics-commons/issues/1141) — Problem proposal for PC-90073 (fixed H41 matrix and metric).
- [#1724](https://github.com/OpenRSI-Foundation/physics-commons/issues/1724) — Exact distance $18$ of the sister `[[2970, 1188]]` H33 lifted product (PC-90072).
- [#1740](https://github.com/OpenRSI-Foundation/physics-commons/issues/1740) — $20 \le d \le 24$, mixed-support quantum reduction (`spectrum/`), explicit 15 orbits (615 words, 4,920 classes/sector, span 1,020), and reduction of the minimum-weight class count to $8 C_{24}$.
- [#2043](https://github.com/OpenRSI-Foundation/physics-commons/issues/2043) — First proof of $d_X = d_Z = d = 24$ (cutoff 23 exclusion), explicitly leaving exact $C_{24}$ open.

## Files

- `proof.md` — Complete theorem-by-theorem mathematical proof (Sections 1–6) and table of all 15 exact orbits.
- `replan24.py` — Generates `plan24.txt` covering all $1{,}940{,}380$ admissible weight profiles through weight $24$ (`cap = 2e9`, `max_half = 9`, `max_block = 8`, SHA-256 `5d6445d6c3145c453b03fa2ee46839c445ea81081d05cb904d48b9a704825b26`).
- `solver_bloom.cpp` — Engine 1 ($m_1(x)$, descending high-pivot lifts, $K=4096$ two-stage Bloom filter, largest-block anchor, canonical `C_24` ownership).
- `solver_radix.cpp` — Engine 2 (independent clean-room zero-Bloom deterministic LSD radix-sort + two-pointer merge, complementary $m_2(x)$, ascending low-pivot lifts, smallest-block anchor).
- `dispatch24.py` / `collect24.py` — Memory- and thread-aware shard partitioning (`2,498` shards) and collection/deduplication checker.
- `audit24.py` — Cyclotomic factorization proof check, independent schedule/coverage/`uint64`-overflow audit, controls (cutoff-12, known weight-24 recovery/ownership, 84 planted tests, tie-break ownership, `d=8` boundary), and independent verification of all 615 words and 4,920 logical classes in both sectors.
- `records24_bloom.txt` / `records24_radix.txt` — Complete 2,498-shard transcripts from both engines (identical byte for byte).
- `c24_orbits.txt` — All 15 canonical weight-24 orbit representatives (one per 41-cycle, sorted).
- `columns.txt` / `check12.log` / `spectrum/` — Self-contained matrix columns, cutoff-12 reference, and complete mixed-support quantum reduction (`spectrum/run.sh`, 30/30 hashes verified).
- `verify.py` / `verification_output.txt` — Self-contained verification driver and verbatim passing output.
- `trace/log.md` / `trace/session_trajectory_redacted.jsonl` — UTC-timestamped calculation and verification log.
- `SHA256SUMS` — Integrity checksums for all tracked files in this directory.

## Quick Verification

Requires 64-bit Linux, GNU C++20 (`g++` with `__uint128_t` and `-pthread`), Python 3.10+, and POSIX shell. No network or external Python packages are needed.

```sh
sha256sum -c SHA256SUMS
python3 -BS verify.py                # Full audit, controls, dual-engine check, C_24=615, 8*C_24=4920, spectrum/run.sh
python3 -BS verify.py --skip-spectrum # Faster audit skipping spectrum/run.sh
python3 -BS verify.py full --jobs 8  # Full replay of both C++20 engines (allow tens of CPU-hours and ~21 GiB RAM/large shard)
```

## Contributor

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)
