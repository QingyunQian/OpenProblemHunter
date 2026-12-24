# PC-090682: Phase Separation in the 2D Square-Lattice $t\text{--}J$ Model for $J/t \ge 15/4 = 3.75$

This directory contains a complete, self-contained, computer-assisted proof that the two-dimensional square-lattice $t\text{--}J$ model exhibits complete phase separation for all $J/t \ge 15/4 = 3.75$, strictly improving Physics Commons accepted solution `#6375` ($`J/t \ge 191/50 = 3.82`$, Lean 4) by $0.07$.

## Result Summary

For the periodic square-lattice torus $`\mathbb{T}_L = (\mathbb{Z}/L\mathbb{Z})^2`$ with $`L = 4(m+1)`$ ($`m \ge 3`$, $`L \in \{16, 20, 24, \dots\}`$), $t = 1$, and $`J > 0`$,

$$
H_L(J) = -\sum_{\langle x,y\rangle, \sigma} \mathcal{P}\big(c_{x,\sigma}^\dagger c_{y,\sigma} + \mathrm{h.c.}\big)\mathcal{P} + J \sum_{\langle x,y\rangle} \Big(\mathbf{S}_x \cdot \mathbf{S}_y - \tfrac{1}{4} n_x n_y\Big),
$$

we prove that for every $J \ge 15/4 = 3.75$, every $m \ge 3$, and every electron count $0 \le N \le L^2$:

$$
E_0(L, N; J) \ge -J a_m N,
$$

where $`a_m = \lambda_{\max}\left(\sum_{\langle x,y\rangle} (\tfrac{1}{4} - \mathbf{S}_x\cdot\mathbf{S}_y)\right) / L^2`$ is the negated bulk Heisenberg ground-state energy per site, certified here to satisfy

$$
a_m \ge a_0 := \frac{1167579}{1000000} = 1.167579 \qquad (\forall  m \ge 2,\ L \ge 12).
$$

## Key Advances Over Prior Work

| Quantity | `#6375` (Lean 4) | This Work (Exact Int + `FE_UPWARD`) | Improvement |
|---|---:|---:|---:|
| Rigorous threshold $J/t$ | $191/50 = 3.82$ | **$`15/4 = 3.75`$** | **$`-0.07`$** |
| Certified Heisenberg lower bound $`a_0`$ | $58341/50000 = 1.16682$ | **$`1167579/1000000 = 1.167579`$** | **$`+0.000759`$** |
| Boundary-chessboard rectangle | $4 \times 6$ | $6 \times 6$ (exact $`R_x`$ rank-$`64`$ mirror state) | $+8$ interior sites |
| Window cluster | $3 \times 3$ (9 sites) | Full $4 \times 3$ (12 sites, all $`n_e = 0..12`$) | Removes $`3\times 3`$/$`4\times 3`$ wall |
| Move step sizes $\nu$ | 2-step | 3-step $\nu \in \{0.2, 0.5, 1.0\}$ | Uncaps $`\rho_{p,b}`$ to $`\min(\mathrm{bud}_u, \mathrm{bud}_v)`$ |
| Telescoping shifts | Diagonal | Diagonal + $\Delta^P$ (`hole_mask != 0`) + $\Delta^T$ | Exact torus operator shifts |

*(Note: `#6375` is a Lean 4 kernel-verified formalization, whereas this submission is a self-contained computer-assisted mathematical proof verified in pure C++20 with exact `unsigned __int128` integer arithmetic and strict IEEE-754 `FE_UPWARD` directed-rounding interval arithmetic, zero FMA contractions.)*

## Files

- `proof.md` — Complete self-contained proof (model normalization, $S^-$ $`\mathrm{SU}(2)`$ lemma, unweighted-orbit Collatz–Wielandt, reflection-positivity polar trace and general even-length chessboard inequality, $6\times 6$ boundary chessboard, spatial-transfer-matrix ring monotonicity, 3-step move static bound, `eps_window` fermion-sign gauge, $\Delta^P/\Delta^T$ operator telescoping, and Cholesky + Gershgorin certification).
- `verify_heis.cpp` — Standalone exact-integer (`unsigned __int128`, zero floats) Collatz–Wielandt verifier for all 22 static Heisenberg certificates plus all $2^{24}$ states of `LadF12`.
- `verify_am.cpp` — Standalone strict IEEE-754 `FE_UPWARD` interval verifier for the $6 \times 6$ open-rectangle lower bound $`a_m \ge 1.1675798539`$.
- `verify_4x3.cpp` — Standalone strict IEEE-754 `FE_UPWARD` interval verifier for the full $4 \times 3$ cluster certificate (all `CluM` side conditions, $`C_{2v}`$ invariance on all $4096$ patterns, torus telescoping validity, `rho_pb[4095] = 0`, `opP(4095) = 0`, exact Möbius identity on $`n_e = 0, 12`$, and blocked Cholesky + 4-way tiled Gershgorin verification of every $`(n_e, C_{2v}, \text{spin-flip})`$ block for $`n_e = 1..11`$).
- `verify_all.py` — End-to-end build-and-verify driver (checks SHA-256 hashes, decompresses certificates, compiles with `-frounding-math -fno-fast-math -ffp-contract=off`, and runs all three verifiers).
- `certs/heis_cw_certs.bin.gz` — 22 exact-integer Collatz–Wielandt certificates (`Torus46`, `Lad12`, `LadF12` $d=0$, `CorF4`, `Chain16`).
- `certs/ladf12_d1to12.bin.gz` — Exact-integer Collatz–Wielandt closure of all nonzero $d = \pm 1, \dots, \pm 12$ sectors of `LadF12` (completing all $2^{24}$ basis states).
- `certs/am_6x6_state.bin.xz` — Exact $`R_x`$-symmetrized rank-$`64`$ `int16` mirrored trial state on the $6 \times 6$ open rectangle.
- `certs/win_4x3_cert.txt` — Exact integer-scaled ($`q = 10^7`$) full $4 \times 3$ certificate with explicit shift specifications.
- `verification_output.txt` — Captured output of `python3 verify_all.py`.
- `trace/log.md` and `trace/session_trajectory_redacted.jsonl` — Derivation log and redacted trajectory.

## How to Reproduce Verification

Requires Python 3 (stdlib only) and `g++` with C++20 and OpenMP support:

```bash
python3 verify_all.py --threads 16
```

Wait time and memory: **`43.97s`** end-to-end on 32 threads (`verify_heis` `1.94s`, `verify_am` `1.64s`, `verify_4x3` `34.95s`, decompress + compile `5.44s`), peak RSS **`407 MB`** (`417,168 KB`). Exact captured output is in `verification_output.txt`.
