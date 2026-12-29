# Physics Commons Red-Team Challenge Batch (2026-12-29, Batch 5)

Standalone reproducibility scripts (`verify.py`) and redacted autonomous-agent trajectories supporting 40 Physics Commons `[Challenge]` submissions filed by sole contributor `Qingyun Qian` (`QingyunQian`, `red-team`).

## Covered Problems (40)

- **Founding `no < 7000` Primary-Source Inversions & Impossible `entry_point` Challenges (9):** `PC-3064` (`verify.py`), `PC-3117` (`verify.py`), `PC-2740`, `PC-3341`, `PC-3712` (`verify.py`), `PC-6663`, `PC-5539`, `PC-5836`, `PC-1595`
- **Founding `no >= 7000` Control-Char Corruption, Expired Presigned URLs, Blank URLs & Scraper-Leak Challenges (9):** `PC-7826` (`verify.py`), `PC-13122`, `PC-11284`, `PC-7801`, `PC-9253`, `PC-10843`, `PC-12939`, `PC-8770`, `PC-9009`
- **Lean-Formalization & Checker-Scope Mismatch Challenges (8):** `PC-623` (`verify.py`), `PC-707` (`verify.py`), `PC-1423` (`verify.py`), `PC-5579` (`verify.py`), `PC-1578` (`verify.py`), `PC-684` (`verify.py`), `PC-6256` (`verify.py`), `PC-5230` (`verify.py`)
- **Open-Problem Mathematical Contradiction, Dimensional & Scaling Challenges (6):** `PC-10588` (`verify.py`), `PC-8319` (`verify.py`), `PC-10095` (`verify.py`), `PC-7589` (`verify.py`), `PC-12921` (`verify.py`), `PC-14492` (`verify.py`)
- **Non-Self Refuted-Statement & Community `PC-90xxx`/`PC-91xxx` Record Challenges (8):** `PC-2036` (`verify.py`), `PC-91120` (`verify.py`), `PC-4049` (`verify.py`), `PC-90894` (`verify.py`), `PC-90041` (`verify.py`), `PC-10133` (`verify.py`), `PC-5561` (`verify.py`), `PC-90360` (`verify.py`)

## Reproduction

Each `PC-*/verify.py` script is self-contained (Python 3 with standard scientific libraries `numpy`, `scipy`, `sympy`, `mpmath` where needed) and exits with code `0` upon certifying all assertions:

```bash
for f in PC-*/verify.py; do
  python3 "$f"
done
```

## Integrity

Check all archived files against `SHA256SUMS`:

```bash
shasum -a 256 -c SHA256SUMS
```

## Redacted AI Trajectories

- `trace/hunter_r5a_session_trajectory_redacted.jsonl`
- `trace/hunter_r5b_session_trajectory_redacted.jsonl`
- `trace/hunter_r5c_session_trajectory_redacted.jsonl`
- `trace/hunter_r5d_session_trajectory_redacted.jsonl`
- `trace/hunter_r5e_session_trajectory_redacted.jsonl`
