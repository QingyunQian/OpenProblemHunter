# OpenPhysics-Bench Problem 25 (`tammes-spherical-codes`) — 100% From-Scratch L3 Packings & New Zero-Rattler $N = 400$ Record

This directory contains 100% from-scratch spherical codes on $S^2$ for all ten benchmark sizes $N \in \{72, 85, 100, 110, 130, 150, 161, 218, 250, 400\}$ of **OpenPhysics-Bench Problem 25 (`tammes-spherical-codes`)**, generated without ever accessing, downloading, or seeding from any published 3D spherical-code coordinate table for $N \ge 50$.

## Key Results

- **New zero-rattler world record at $`N = 400`$**:
  - Certified exact upper bound $`\max_{i<j} \langle \hat{x}_i, \hat{x}_j \rangle \le 0.98288258603476607874`$ ($`\theta_{\min} \ge 10.6164216824^\circ = 0.185291513358\text{ rad}`$), with **$`E = 798`$ active contacts and $0$ rattlers** (first-order jammed with strictly positive LP self-stress).
  - Strictly improves upon:
    - the frozen 2026-11-03 benchmark record (`0.982905526758`, A. Jay 2026) by **`+2.2941e-5`** (`67.29×` full target gain, instance score `100.0000`);
    - the live Henry Cohn Table of Spherical Codes entry (`0.982882642345`, V. Borisov 2026, checked 2026-12-17) and `#535` (`0.982882642345`, table-seeded local polish) by **`+5.6310e-8`** (`+3.058e-7 rad`);
    - the prior from-scratch accepted submission `#838` (`0.982883515701`) by **`+9.2967e-7`**.
- **From-scratch frozen-record beats at $N = 250$ and $N = 161$ (with honest live-table qualification)**:
  - **$`N = 250`$**: $`\max_{i<j} \langle \hat{x}_i, \hat{x}_j \rangle \le 0.97280086199935798280`$ ($`\theta_{\min} \ge 13.3938217790^\circ`$, $E = 466$, jammed). Beats the frozen 2026-11-03 record (`0.972802667761`, I. Vahteristo 2026) by **`+1.8058e-6`** (`3.33×` full target gain, instance score `100.0000`), beats `#838` (`0.972800885003`) by **`+2.3004e-8`**, and reproduces the live 2026-12-17 Cohn table entry (`0.972800862000`, V. Borisov 2026) 100% from scratch rather than setting a new record beyond it.
  - **$`N = 161`$**: $`\max_{i<j} \langle \hat{x}_i, \hat{x}_j \rangle \le 0.95812715988111136306`$ ($`\theta_{\min} \ge 16.6391462078^\circ`$, $E = 313$, jammed). Beats the frozen 2026-11-03 record (`0.958127174616`, A. Jay 2026) by **`+1.4735e-8`** (`76.5394` official checker pts) via from-scratch $`162(D_3) \to 161`$ single-vacancy crystal doping, reproducing Henry Cohn's 2026-11-24 live table entry (`0.958127159882`) rather than setting a new record beyond it.
- **Exact matches on all 7 remaining sizes** ($`N \in \{72, 85, 100, 110, 130, 150, 218\}`$): 100% from scratch, all first-order jammed, exact unit-norm precision $`|\|x_i\|_2 - 1| \le 7.90 \times 10^{-26}`$.
- **Expected official checker verdict**: `valid = true`, `level = "A"`, `milestone = "L3"`, `score = 48.6539` (Judge `P = 41.3187`), 3 beats (`N = 161, 250, 400`, of which `N = 250, 400` exceed the full $10^{-5}$ relative angle gain target) and 7 matches.

## Certified Summary Table

`submission/tammes.json` SHA-256: `7e2140b82b8352bd481c1bfdbdd57a1ca18485a8b7bf9eb435404fec5ee7a4e6`

| $N$ | Frozen Record (2026-11-03) | Live Cohn Table (2026-12-17) | Certified $`\cos_{\max}^{\text{hi}}`$ ($`2^{-256}`$) | $`\theta_{\min}^{\text{lb}}`$ (deg) | Gain vs Frozen | Gain vs Live | Status | $E$ | Rattlers | Jammed |
|---:|---:|---:|---:|---:|---:|---:|:---|---:|---:|:---:|
| `72` | `0.906849285445` | `0.906849285445` | `0.90684928544443990032` | `24.9264860811` | `+5.601e-13` | `+5.601e-13` | `match` | `147` | `0` | `True` |
| `85` | `0.922004026342` | `0.922004026342` | `0.92200402634177023877` | `22.7791620713` | `+2.297e-13` | `+2.297e-13` | `match` | `162` | `3` | `True` |
| `100` | `0.933385128903` | `0.933385128903` | `0.93338512890256890440` | `21.0312020002` | `+4.311e-13` | `+4.311e-13` | `match` | `192` | `3` | `True` |
| `110` | `0.939026290863` | `0.939026290863` | `0.93902629086282466310` | `20.1113276020` | `+1.754e-13` | `+1.754e-13` | `match` | `218` | `0` | `True` |
| `130` | `0.948266309315` | `0.948266309315` | `0.94826630931409096683` | `18.5103521668` | `+9.091e-13` | `+9.091e-13` | `match` | `270` | `0` | `True` |
| `150` | `0.955020893900` | `0.955020893900` | `0.95502089389951008863` | `17.2498165542` | `+4.899e-13` | `+4.899e-13` | `match` | `300` | `0` | `True` |
| `161` | `0.958127174616` | `0.958127159882` | `0.95812715988111136306` | `16.6391462078` | `+1.473e-08` | `+8.886e-13` | `beat` (repro live) | `313` | `4` | `True` |
| `218` | `0.968881995145` | `0.968881995145` | `0.96888199514470251400` | `14.3309896087` | `+2.974e-13` | `+2.974e-13` | `match` | `430` | `2` | `True` |
| `250` | `0.972802667761` | `0.972800862000` | `0.97280086199935798280` | `13.3938217790` | `+1.806e-06` | `+6.420e-13` | `beat` (repro live) | `466` | `18` | `True` |
| **`400`** | `0.982905526758` | `0.982882642345` | **`0.98288258603476607874`** | **`10.6164216824`** | **`+2.294e-05`** | **`+5.631e-08`** | **`beat` (NEW WR)** | **`798`** | **`0`** | **`True`** |

## Quick Verification & Reproduction

### 1. Independently verify `submission/tammes.json`
```bash
python3 verify_all.py
```
Runs pure-stdlib exact integer $2^{-256}$ certification over all $184{,}089$ pairs (`verify_exact.py`), an independent `fractions.Fraction` + 80-digit `Decimal` check of unit norms and strict record inequalities, and (when NumPy/SciPy are installed) first-order LP jamming certification across all 10 instances.

### 2. Re-equalize & repackage from the 10 float64 winning checkpoints
```bash
python3 package_and_certify.py .
```
Rebuilds `submission/tammes.json` from `winners/*.npy` via 65-digit `Decimal` active-contact LSQR equalization and re-certifies all 184,089 pairs.

### 3. Build and run the GPU/CPU search from scratch
```bash
nvcc -O3 -arch=sm_80 tammes_gpu.cu -o tammes_gpu
nvcc -O3 -arch=sm_80 tammes_gpu_v2.cu -o tammes_gpu_v2
```
Exact deterministic commands and RNG seeds for all 10 instances are recorded in `winners/manifest.json`.

## Files
- `submission/tammes.json`: Official-schema spherical-code submission (25 fractional digits per coordinate, $`|\|x_i\|_2 - 1| \le 7.90 \times 10^{-26}`$).
- `proof.md`: Technical description of the GPU/SLP/exact-certification methodology and structural analysis of all 10 packings.
- `verify_all.py`, `verify_exact.py`, `verification_output.txt`, `verification_report.json`: Independent exact integer/rational/Decimal verification suite and captured output.
- `tammes_gpu.cu`, `tammes_gpu_v2.cu`, `dope_crystals.py`, `slp_polish.py`, `hop_slp_elite.py`, `package_and_certify.py`: Complete CUDA FP64 and Python/HiGHS solver pipeline.
- `winners/`: Deterministic seed manifest (`manifest.json`) and the 10 pre-equalization double-precision checkpoints.
- `log.md`: Chronological experiment and verification log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted development, search, and verification trajectory (269 events).
- `SHA256SUMS`: SHA-256 manifest of all committed files.
