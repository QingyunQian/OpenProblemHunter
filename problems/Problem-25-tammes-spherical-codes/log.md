# Research & Verification Log — Problem 25 (`tammes-spherical-codes`)

## Phase 1: Specification Audit & Verifier Construction
- Verified exact Problem 25 task specification, frozen 2026-11-03 record table (`a9458f93be3a`), L0–L4 milestone rules, and `submission/tammes.json` JSON schema (25-decimal-place coordinate strings under keys `"72"`..`"400"`) from `tasks.json`, the official OpenRSI setup/review documents (`tammes-spherical-codes-setup-results-1.pdf`, `-3.pdf`), and public Physics Commons issue documentation (`#241`, `#535`, `#838`). Zero external spherical-code coordinate files were downloaded or inspected.
- Implemented pure-stdlib exact integer $2^{-256}$ verifier `verify_exact.py` scanning all $184{,}089$ pairs with no floating-point shortcuts; calibrated scoring formula against published checker verdicts.

## Phase 2: A800 FP64 CUDA Engine v1 & v2 + HiGHS SLP Polish
- Built `tammes_gpu.cu` (shared-memory FP64 soft-sphere FIRE + IDNS with point-group symmetry seeding and mid-run symmetry breaking) and `slp_polish.py` (parallel HiGHS tangent-space sequential linear programming).
  - Immediately matched $N = 72$ ($D_3$, `0.906849285444440`) and $N = 130$ ($D_5$, `0.948266309314091`), and reached `0.9828827607` at $N = 400$ ($D_5 \to C_1$, already beating the frozen record by $+2.28 \times 10^{-5}$).
- Built `tammes_gpu_v2.cu` adding FIRE-accelerated Riesz ($p = 2 \to 6 \to 12$) warmup, Langevin thermal billiard annealing, memetic population crossover, and full point-group library ($D_{kd}, D_{kh}, S_{2k}, T, O, I$).
  - Matched $N = 85$ (`C1`), $N = 100$ (`C1`), $N = 110$ (`S6 -> C1` + refinement), $N = 150$ (`D5d -> C1`, independently confirmed by `O, T, D3, S6, 152->150, 148->150`), and $N = 218$ (`C3 -> C1`, independently confirmed by `D3, D3d`).
  - Reached `0.9728009177` at $N = 250$ (`D2 -> C1`), beating the frozen record by $+1.75 \times 10^{-6}$.

## Phase 3: Magic-Crystal Defect Doping (`N = 161`) & Dual-Multiplier SLP Basin Hopping (`N = 250, 400`)
- Implemented `dope_crystals.py`: crystallized $N = 162$ under $D_3$ and $D_2$, performed single-vacancy doping $162 \to 161$, relaxed with `tammes_gpu_v2` + `slp_polish.py`, and landed directly at `0.958127159881111` (beating frozen record by $+1.4735 \times 10^{-8}$, matching Cohn 2026-11-24).
- Implemented `hop_slp_elite.py` (HiGHS LP dual-multiplier self-stress bottleneck targeting + soft-mode SVD escapes + T1 edge flips + SLP re-polish):
  - $N = 250$: dropped from `0.9728009177` $\to$ **`0.972800861999358`** (strictly beating `#838`'s `0.972800885003` by $+2.3004 \times 10^{-8}$ and matching V. Borisov's live 2026-12-17 Cohn table entry `0.972800862000` from scratch).
  - $N = 400$: dropped sequentially `0.9828827607` $\to$ `0.9828826423` $\to$ `0.9828826198` $\to$ `0.9828826135` $\to$ **`0.982882586034766`** (zero rattlers, $E = 798$, strictly beating V. Borisov's live 2026-12-17 Cohn table entry `0.982882642345` and `#535` by $+5.6310 \times 10^{-8}$, and `#838` by $+9.2967 \times 10^{-7}$).
- Conducted extensive L4 search waves on $N = 218$ (45 symmetry/doping/slow-anneal runs), $N = 161$ (49 runs), and $N = 150$ (14 runs); all converged to the known sharp basins, documenting the search landscape for future L4 efforts.

## Phase 4: 65-Digit Equalization, Live-Table Check, and Independent Verification
- Ran `package_and_certify.py` to perform 65-digit `Decimal` LSQR active-contact equalization, emit `submission/tammes.json` (`SHA-256: 7e2140b82b8352bd481c1bfdbdd57a1ca18485a8b7bf9eb435404fec5ee7a4e6`), and certify all 10/10 instances as first-order jammed with $|\|x_i\|_2 - 1| \le 7.90 \times 10^{-26}$.
- Checked live summary entries on `https://spherical-codes.org/` on 2026-12-17 (summary HTML only; zero coordinate files downloaded) to ensure exact, up-to-date novelty qualification for $N = 161, 250, 400$.
- Executed independent verification suite `python3 verify_all.py`: all 184,089 pairs passed exact integer $2^{-256}$ certification, exact `Fraction` + 80-digit `Decimal` audit, and HiGHS LP positive self-stress jamming checks.
