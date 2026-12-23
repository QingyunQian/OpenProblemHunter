# OpenPhysics-Bench Problem 19 (`labs-bernasconi`) — Length-527 Skew-Symmetric Record `E = 18,727` (`F = 7.415203`, `L3`)

This directory contains a 100% first-principles, bit-for-bit deterministically replayed length-$`n = 527`$ binary sequence for **OpenPhysics-Bench Problem 19 (`labs-bernasconi`)**, achieving exact aperiodic autocorrelation energy **$`E = 18{,}727`$** and merit factor **$`F = 277{,}729 / 37{,}454 \approx 7.415203`$**.

## Key Results

- **Primary Champion (`n = 527`)** in `submission/sequences.json` (`SHA-256: 85feea62495cf0ed07261acc99d58f48686a393333bf947bad9208444228347c`):
  - Exact energy: **$`E = 18{,}727`$** ($`F = 277{,}729 / 37{,}454 \approx 7.41520265`$), skew-symmetric (`odd_lag_E = 0`), peak sidelobe `PSL = 29`.
  - **Beats the frozen benchmark record** ($`R_{527} = 19{,}343`$, $`F = 7.1791`$) by **`-616`** (`official score = 41.016863`, milestone **`L3`**).
  - **Beats the accepted community length-527 record `#159`** ($`E = 19{,}199`$, $F = 7.2329$, `score = 32.575`) by **`-472`** (`+8.44` official score points).
  - *(Context: in the gated formal OpenPhysics-Bench runs, 24/25 runs remained at L0/L1 `score <= 28.51`, while one formal run `a63-labs-astra63-1` reached `score = 59.1875`; our result sets a new accepted-community benchmark for `n = 527` with complete 38.6 s deterministic replay provenance and zero external sequence tables ever accessed.)*
  - **Exhaustively certified locally optimal** under all 1-flip and 2-flip moves in full unrestricted space (`verify_all.py`), plus `2,000,301` pivots / `33,444,011` unique full-space states explored up to `popE = 22,399` (`labs_gpu_impxlast_full.cu`) and exact 136-bit subspace optimality (`labs_gpu_exact_lns_saw.cu`).
- **Secondary Independent Record Beat (`n = 527`)** in `data/all_lengths_summary.json`:
  - Exact energy **$`E = 19{,}263`$** ($`F = 7.208872`$, `PSL = 25`, beats $`R_{527} = 19{,}343`$ by `-80`), 8-symmetry Hamming distance **`200 / 527`** from `18,727`, independently bit-for-bit replayed from a distinct prefix `[19, 19, 5, 9]`.
- **Zero-Excess Outer-Tail Potential Principle**:
  - For odd skew-symmetric sequences $`s_{n-1-i} = (-1)^{i+m} s_i`$, 4-run chirp-modulated prefixes $`[a, a, c, d]`$ with odd $a$ and $`c < d`$ (e.g., `[19, 19, 5, 7]`, $`p = 50`$) achieve the exact theoretical lower bound $`U(p) = \sum_{r} C_{n-1-2r}^2 = \text{lags}`$ ($`|C_{n-1-2r}| \equiv 1`$, $`U/\text{lags} = 1.00`$).

## Quick Verification & Deterministic Replay

### 1. Independent Exact Big-Int + 1-Flip & 2-Flip Verification (Pure Stdlib, ~1 s)
```bash
python3 verify_all.py
```

### 2. Bit-for-Bit Deterministic GPU Replay (38.6 s total on NVIDIA A800, CUDA 12.1)
```bash
nvcc -O3 -arch=sm_80 -o labs_gpu_dp4a_saw labs_gpu_dp4a_saw.cu
./labs_gpu_dp4a_saw --selftest
./labs_gpu_dp4a_saw 527 0 432 12000 65 35009 replay_18727_lock 50 provenance/pref_fin09_191957.txt
./labs_gpu_dp4a_saw 527 0 432 12000 45 36009 replay_18727_unf 0 replay_18727_lock_elites.txt
```
Stage 1 hits `E = 20,295` in `21.8 s`; Stage 2 unfreezes to **`E = 18,727`** at generation `10`, walker `342` (`4.1 s` into Stage 2), matching `provenance/replay_18727_unf_checkpoints.jsonl` and `submission/sequences.json` bit-for-bit.

## Files
- `submission/sequences.json`: Official-schema Problem 19 submission (`version: 1`, length `527`).
- `proof.md`: Mathematical formulation, outer-tail lower bound analysis, GPU solver architecture, and optimality certificates.
- `verify_all.py`, `verify_labs.py`, `verification_output.txt`: Pure-stdlib exact big-int verifier and captured output.
- `labs_gpu_dp4a_saw.cu`, `labs_gpu_impxlast_full.cu`, `labs_gpu_exact_lns_saw.cu`, `labs_gpu_bh_saw.cu`, `labs_gpu_128kb_plunge.cu`: Native CUDA (`sm_80`) solver and certification suite.
- `provenance/`: Seed prefix files, full Stage-1/Stage-2 deterministic replay logs, checkpoint JSONLs, and elites for both `18,727` and `19,263`.
- `data/all_lengths_summary.json`: Complete summary across primary/secondary `527` beats and best discovered sequences on `493`, `455`, `451`.
- `log.md`: Chronological experiment and verification log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted development, search, and verification trajectory (959 events).
- `SHA256SUMS`: SHA-256 manifest of all committed files.
