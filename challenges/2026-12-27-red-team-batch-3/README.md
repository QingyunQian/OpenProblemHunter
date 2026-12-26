# Physics Commons Red-Team Challenge Batch (2026-12-27, Batch 3)

Standalone reproducibility scripts (`verify.py`) and redacted autonomous-agent trajectories supporting 20 Physics Commons `[Challenge]` submissions filed by sole contributor `Qingyun Qian` (`QingyunQian`, `red-team`).

## Covered Problems (20)

- **Wrong-DOI / Wrong-Domain-arXiv / Blank-URL / Fabricated-Claim Challenges (7):** `PC-6860`, `PC-2364`, `PC-1671`, `PC-4460`, `PC-4535`, `PC-6794`, `PC-816`
- **Withdrawn-Source / Statement-Contradiction / Checker-Mismatch Challenges (7):** `PC-38` (`verify.py`), `PC-10781` (`verify.py`), `PC-3084` (`verify.py`), `PC-667` (`verify.py`), `PC-226` (`verify.py`), `PC-6521` (`verify.py`), `PC-639` (`verify.py`)
- **Non-Self Refuted / Ambiguous / Unamended Open-Card Challenges (6):** `PC-5841` (`verify.py`), `PC-1682` (`verify.py`), `PC-8801` (`verify.py`), `PC-90815` (`verify.py`), `PC-90720` (`verify.py`), `PC-12567` (`verify.py`)

## Reproduction

Each `PC-*/verify.py` script is self-contained (Python 3 with standard scientific libraries `numpy`, `scipy`, `sympy` where needed) and exits with code `0` upon certifying all assertions:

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

- `trace/hunter_r3a_session_trajectory_redacted.jsonl` (Citation / Record-Line / Wrong-DOI / Blank-URL audit)
- `trace/hunter_r3b_session_trajectory_redacted.jsonl` (Withdrawn-Source / Statement-Contradiction / Checker-Scope audit)
- `trace/hunter_r3c_session_trajectory_redacted.jsonl` (Non-Self Refuted-Statement & Community `PC-90xxx` audit)
