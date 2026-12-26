# Physics Commons Red-Team Challenge Batch (2026-12-27, Batch 2)

Standalone reproducibility scripts (`verify.py`) and redacted autonomous-agent trajectories supporting 20 Physics Commons `[Challenge]` submissions filed by sole contributor `Qingyun Qian` (`QingyunQian`, `red-team`).

## Covered Problems (20)

- **Citation / Record-Line / Unrefereed-Preprint Challenges (7):** `PC-527` (`verify.py`), `PC-12622` (`verify.py`), `PC-10746`, `PC-386`, `PC-3575`, `PC-13174`, `PC-2188`
- **Statement-Contradiction & Checker-Scope Mismatch Challenges (5):** `PC-2444` (`verify.py`), `PC-2102` (`verify.py`), `PC-967` (`verify.py`), `PC-274` (`verify.py`), `PC-5697` (`verify.py`)
- **Non-Self Refuted-Statement & Pre-Proposal Superseded Record Challenges (8):** `PC-90646`, `PC-90272` (`verify.py`), `PC-90058` (`verify.py`), `PC-12559` (`verify.py`), `PC-4193` (`verify.py`), `PC-3778` (`verify.py`), `PC-3086` (`verify.py`), `PC-15178`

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

- `trace/hunter_r2a_session_trajectory_redacted.jsonl` (Citation / Record-Line / Blank-URL / Unrefereed-Preprint audit)
- `trace/hunter_r2b_session_trajectory_redacted.jsonl` (Statement-Contradiction & Checker-Scope / Lean audit)
- `trace/hunter_r2c_session_trajectory_redacted.jsonl` (Non-Self Refuted-Statement & Community `PC-90xxx` audit)
