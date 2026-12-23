# PC-090091 · Independent Lower-Bound Proof ($`d \ge 32`$) and Bounds ($`32 \le d \le 48`$) for `BB_1080_4`

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Result:** For the fixed `[[1080, 4]]` bivariate bicycle CSS code `BB_1080_4` (`BB_1080_4_34to48`) on $`\mathbb{Z}_{18} \times \mathbb{Z}_{30}`$ with $A = X^{15} + Y^{13} + Y^{14}$ and $B = Y^{23} + X^9 + X^{17}$,

$$
d_X = d_Z = d, \qquad 32 \le d \le 48.
$$

Neither $`\ker(H_Z)`$ nor $`\ker(H_X)`$ contains any nontrivial logical operator of Hamming weight $W \le 30$, providing the first complete, self-contained, independently replayable lower-bound certification ($`d \ge 32`$) alongside $`\mathbb{F}_2`$-verified weight-48 witnesses in both sectors ($`d \le 48`$).

## Contents

- [`proof.md`](proof.md) — Complete mathematical and computer-assisted proof (frozen SHA-256 and algebraic checks, even-weight parity via $`\mathbf{1}_{1080} \in \operatorname{row}(H_X) \cap \operatorname{row}(H_Z)`$, Tanner girth $\ge 6$, exact $`p_{\text{dual}}`$ sector exchange $`d_X = d_Z`$, $`3`$-block $A^T$ decomposition proving $`v_L = 0 \implies |v| \ge 66`$, lossless $`271`$-class canonical $`q_2`$ partition, Girth-$`\ge 6`$ Cercelescu erasure soundness proof, complete $W \le 30$ exhaustion, and weight-48 $`X`$/$`Z`$ witnesses).
- [`BB_1080_4_34to48_Hx.txt`](BB_1080_4_34to48_Hx.txt), [`BB_1080_4_34to48_Hz.txt`](BB_1080_4_34to48_Hz.txt) — Byte-pinned frozen parity-check matrices from DistQLDPC Tier 5.
- [`solve_pc90091.cpp`](solve_pc90091.cpp) — Standalone zero-dependency C++20/OpenMP exact kernel-weight search engine emitting deterministic per-$`q_2`$ transcripts.
- [`verify_all.py`](verify_all.py) — Pure Python 3 standard-library independent audit and replay suite (SHA-256 digests, algebraic construction, $`\mathbb{F}_2`$ ranks and orthogonality, even parity, girth $\ge 6$, $`p_{\text{dual}}`$ isomorphism, $`3`$-block $A^T$ kernel minimum $66$, canonical `valid_q2`, weight-48 witnesses, transcript validation, UBSan+ASan replay, and `-O3` bit-exact replay).
- [`positive_controls.py`](positive_controls.py) — Positive boundary controls against the unmodified C++ binary (origin and shifted punctured-$`H_X`$ weight-6 witness recovery, `--no-erasure` cross-check, and OpenMP thread-count determinism).
- [`audit_transcripts.py`](audit_transcripts.py) — Exhaustive negative transcript mutation audit rejecting malformed headers, totals, and per-$`q_2`$ rows across all transcripts.
- [`transcripts/`](transcripts/) — Exact deterministic per-$`q_2`$ transcripts (`tr_X_W2.txt`–`tr_X_W30.txt`).
- [`verification_output.txt`](verification_output.txt) — Verbatim verification, sanitizer, positive/negative control, and replay output.
- [`log.md`](log.md) — Chronological engineering, optimization, and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Redacted structured execution trajectory.
- [`SHA256SUMS`](SHA256SUMS), [`LICENSE`](LICENSE), [`NOTICE`](NOTICE) — Integrity manifest and licensing.

## Reproduce Offline

Requires Linux (or macOS for the pure Python quick audit), Python 3.10+, and GCC with C++20 and OpenMP support (reference computation used Python 3.12.3 and GCC 13.3.0; no third-party Python packages are required). From this directory:

```sh
sha256sum -c SHA256SUMS
python3 -IS verify_all.py --quick
python3 -IS audit_transcripts.py
# Compile & run UBSan+ASan W=2..20 check and bit-exact -O3 replay through W=24 (~8s on 48 threads):
OMP_NUM_THREADS=48 python3 -IS verify_all.py --ubsan --replay-w24
# Run all 4 positive boundary controls against the unmodified solver:
OMP_NUM_THREADS=48 python3 -IS positive_controls.py
# Optional full bit-exact replay through W=30:
OMP_NUM_THREADS=48 python3 -IS verify_all.py --replay-full
```

## Sources and Attribution

- OpenRSI Physics Commons problem PC-090091: [Issue #1167](https://github.com/OpenRSI-Foundation/physics-commons/issues/1167).
- DistQLDPC frozen Tier 5 matrices (`BB_1080_4_34to48_Hx.txt`, `BB_1080_4_34to48_Hz.txt`, commit `fae495bce77d6fff2cbb308aaca0676b45c8e98e`): [DistQLDPC](https://github.com/guluchen/DistQLDPC/tree/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5).
- DistQLDPC GH-146 weight-48 $`X`$-sector witness: [`BB_1080_4_34to48.X.w48.txt`](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/BB_1080_4_34to48.X.w48.txt).
- DistQLDPC GH-195 Cercelescu erasure bound notes: [`GH-195/REPORT.md`](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-195/REPORT.md).
- Original code is released under [Apache-2.0](LICENSE) and original proof text and reports under CC BY 4.0. Upstream materials retain their own terms.
