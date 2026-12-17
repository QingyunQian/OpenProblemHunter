# Research & Verification Log — Problem 19 (`labs-bernasconi`)

## Phase 1: Exact Skew-Symmetry Engine & Baseline Exploration
- Built and exact-self-tested native CUDA (`sm_80`) parity-split `__dp4a` skew-symmetric SAW engine `labs_gpu_dp4a_saw.cu` (enforcing exact shifted skew symmetry $s_{n-1-i} = (-1)^{i+m} s_i$ so all odd lags vanish identically; verified `dp4a == scalar == CPU O(n^2)` on all four lengths `451, 455, 493, 527`).
- Explored Legendre/chirp seeds, unrestricted full-space SAW, parallel tempering, simulated annealing, memetic tabu search, and multi-armed bandit restriction classes. Early unrestricted/all-ones-prefix searches reached `E = 20,047` (`F = 6.9269`) at `n = 527`, stalling above `R_527 = 19,343`.

## Phase 2: Outer-Tail Lower-Bound Prefix Discovery (`U/lags = 1.00`)
- Analyzed outer-tail autocorrelation energy $U(p)$ determined by leading runs of skew-symmetric sequences and identified that 4-run chirp-modulated odd-run prefixes `[a, a, c, d]` with odd $a$ and $c < d$ saturate the exact lower bound $U(p) = \mathrm{lags}(p)$ ($|C_{n-1-2r}| \equiv 1$ for every prefix-determined even lag; e.g., `[19, 19, 5, 7]` gives $U/\mathrm{lags} = 25/25 = 1.0000$ vs $250/26 = 9.6154$ for `[20, 20, 5, 7]`).

## Phase 3: Two-Stage Locked-to-Unfrozen Breakthroughs (`E = 19,263` and `E = 18,727`)
- Running Stage 1 locked on `[19, 19, 5, 9]` ($p_{\text{fix}} = 52$, seed `5108`) reached $E = 20{,}639$; unfreezing in Stage 2 (seed `6108`) plunged by `-1,376` to **`E = 19,263`** ($F = 7.208872$, beating $R_{527} = 19{,}343$ by `-80`).
- Running Stage 1 locked on `[19, 19, 5, 7]` ($p_{\text{fix}} = 50$, seed `35009`, `21.8 s`) reached $E = 20{,}295$; unfreezing in Stage 2 (seed `36009`, `16.8 s`, hit at gen `10`, walker `342`, `t = 4.1 s`) plunged by `-1,568` to **`E = 18,727`** ($F = 7.415203$, beating $R_{527} = 19{,}343$ by `-616` and `#159` `19,199` by `-472`, `score = 41.016863`, `L3`).
- Both breakthroughs were independently bit-for-bit deterministically replayed from scratch (`provenance/replay_18727_*.log` and `provenance/replay_19263_*.log`), with 8-symmetry Hamming distance `200 / 527` between them.

## Phase 4: Deep Optimality Certification & Independent Verification
- Audited `E = 18,727` with full-space batched GPU `impxLast` (`2,000,301` pivots / `33,444,011` unique full-space states up to `popE = 22,399`), exact 136-bit skew LNS (`labs_gpu_exact_lns_saw.cu`), 128 KB Bloom plunge (`194M` steps), and basin-hopping SAW (`648M` steps); no lower-energy neighbor was found.
- Formatted `submission/sequences.json` in exact official checker schema (`version: 1`, matching accepted `#159`) and executed independent pure-stdlib exact big-int + exhaustive unrestricted 1-flip & 2-flip verification (`python3 verify_all.py`): all checks passed.
