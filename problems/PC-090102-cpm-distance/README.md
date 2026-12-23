# PC-090102 · Exact Distance $d = 20$ of the `[[740, 378]]` Pair-Partition CPM Code `PP37J5L20`

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Result:** For the fixed `[[740, 378]]` pair-partition CPM CSS code `PP37J5L20` (`PP_J5_L20_P37_S000_A001`) at $`(J, L, P) = (5, 20, 37)`$,

$$
d_X = 20, \qquad d_Z = 20, \qquad d = \min(d_X, d_Z) = 20.
$$

Neither $`\ker(H_X)`$ nor $`\ker(H_Z)`$ contains any nonzero binary vector (logical or stabilizer) of Hamming weight $\le 18$, while both CSS sectors attain weight $20$ via explicit nontrivial logical operators outside the opposing stabilizer row space. This closes Physics Commons open problem **PC-090102** (OpenRSI issue [#1152](https://github.com/OpenRSI-Foundation/physics-commons/issues/1152)), improving the previously known interval $16 \le d \le 20$ to the exact distance $d = 20$.

## Contents

- [`proof.md`](proof.md) — Complete self-contained mathematical and computer-assisted proof (even kernel parity, girth $\ge 6$, $`\mathbb{F}_{2^{36}}`$ MDS block-support theorem across all $15{,}504$ five-by-five minors of $E$ and $D$, explicit weight-20 $X$ and $Z$ logical witnesses, exact 2-row ping-pong zero-slack rushing + $`\mathbb{F}_2`$-linear Delta-XOR pre-filter + 64-bit zero-slack subset sub-solver soundness proof, and full search summary).
- [`PP37J5L20_n740_k378_d16to20.cpm`](PP37J5L20_n740_k378_d16to20.cpm) — Byte-pinned frozen CPM input file (SHA-256 `88f76bb4b0580c04d14df3c591edb2f2d342c8ed310d56881c75438347c7c288`).
- [`solve_pc90102.cpp`](solve_pc90102.cpp) — Standalone zero-dependency C++20/OpenMP exact kernel-weight search engine emitting deterministic 180-group transcripts.
- [`verify_all.py`](verify_all.py) — Pure Python 3 standard-library independent audit and replay suite (CPM hash check, binary CSS orthogonality and ranks, even parity, girth $\ge 6$, all $15{,}504 \times 2$ MDS determinants over $`\mathbb{F}_{2^{36}}`$, weight-20 logical witness rank-increase verification, independent 180-group / 36,000-task depth-4 partition reconstruction, transcript validation, UBSan/ASan replay, and bit-exact C++ replay).
- [`audit_transcripts.py`](audit_transcripts.py) — Exhaustive negative transcript mutation test rejecting every malformed header and row variant across all $14$ transcripts.
- [`positive_controls.py`](positive_controls.py) — Planted girth-6 positive boundary control suite (`W = 12, 14, 16`, degree-2 and degree-4 checks, multi-bit-per-block codewords, and smaller-weight detection inside a larger-$`W`$ run) executed against the unmodified C++ binary.
- [`transcripts/`](transcripts/) — All $14$ exact deterministic 180-group transcripts (`tr_Hx_W6.txt` through `tr_Hx_W18.txt` and `tr_Hz_W6.txt` through `tr_Hz_W18.txt`).
- [`verification_output.txt`](verification_output.txt) — Verbatim verification, sanitizer, positive/negative control, and full $W \le 18$ run output.
- [`log.md`](log.md) — Chronological engineering, optimization, and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Redacted structured execution trajectory.
- [`SHA256SUMS`](SHA256SUMS), [`LICENSE`](LICENSE), [`NOTICE`](NOTICE) — Integrity manifest and licensing.

## Reproduce Offline

Requires Linux (or macOS for the pure Python quick audit), Python 3.10+, and GCC with C++20 and OpenMP support (reference computation used Python 3.12.3 and GCC 13.3.0; no third-party Python packages are required). From this directory:

```sh
sha256sum -c SHA256SUMS
python3 -IS verify_all.py --quick
python3 -IS audit_transcripts.py
# Compile & run UBSan+ASan W=12 check and bit-exact C++20/OpenMP replay through W=16:
OMP_NUM_THREADS=16 python3 -IS verify_all.py --ubsan --replay-w16
# Run all 6 planted girth-6 positive boundary controls against the unmodified solver:
OMP_NUM_THREADS=16 python3 -IS positive_controls.py
# Optional full bit-exact replay through W=18 (~17 min on 128 threads):
OMP_NUM_THREADS=128 python3 -IS verify_all.py --replay-full
```

## Sources and Attribution

- OpenRSI Physics Commons problem PC-090102: [Issue #1152](https://github.com/OpenRSI-Foundation/physics-commons/issues/1152).
- Koki Okada and Kenta Kasai, *Pair-Partition Constructions for CPM-Based Quantum LDPC Codes*, [arXiv:2607.14091](https://arxiv.org/abs/2607.14091) (2026).
- Frozen CPM exponent file: [`PP37J5L20_n740_k378_d16to20.cpm`](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/contributed_codes/jong_yeon_lee/codes/PP37J5L20_n740_k378_d16to20.cpm) (SHA-256 `88f76bb4b0580c04d14df3c591edb2f2d342c8ed310d56881c75438347c7c288`).
- Contributor catalogue and independent weight-20 audit: [`catalog.json`](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/contributed_codes/jong_yeon_lee/catalog.json) and [`PP37J5L20_weight20_audit.json`](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/contributed_codes/jong_yeon_lee/PP37J5L20_weight20_audit.json).
- Original code is released under [Apache-2.0](LICENSE) and original proof text and reports under CC BY 4.0. Upstream materials retain their own terms.
