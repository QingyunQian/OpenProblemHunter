# Physics Commons Red-Team Challenge Batch (2026-12-27, Batch 4)

Standalone reproducibility scripts (`verify.py`) and redacted autonomous-agent trajectories supporting 20 Physics Commons `[Challenge]` submissions filed by sole contributor `Qingyun Qian` (`QingyunQian`, `red-team`).

## Covered Problems (20)

- **Wrong-DOI / Withdrawn-Preprint / Post-Freeze / Leaked-Scraper-Artifact Challenges (6):** `PC-2603`, `PC-10685`, `PC-4684`, `PC-15050`, `PC-16176`, `PC-11266`
- **Lean-Elaboration-Bug / Empty-Class / Scaling-Violation / Refuted-Lemma / Checker-Mismatch Challenges (7):** `PC-27` (`verify.py`), `PC-7259` (`verify.py`), `PC-2442` (`verify.py`), `PC-3299` (`verify.py`), `PC-1142` (`verify.py`), `PC-1975` (`verify.py`), `PC-1725` (`verify.py`)
- **Non-Self Refuted-Statement & Pre-Proposal/Post-Freeze Record Challenges (7):** `PC-90930` (`verify.py`), `PC-90644` (`verify.py`), `PC-3386` (`verify.py`), `PC-90595` (`verify.py`), `PC-90892` (`verify.py`), `PC-12660` (`verify.py`), `PC-11958` (`verify.py`)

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

- `trace/hunter_r4a_session_trajectory_redacted.jsonl` (Wrong-DOI / Withdrawn-Preprint / Post-Freeze / Citation audit)
- `trace/hunter_r4b_session_trajectory_redacted.jsonl` (Lean-Elaboration / Statement-Contradiction / Refuted-Lemma / Checker-Scope audit)
- `trace/hunter_r4c_session_trajectory_redacted.jsonl` (Non-Self Refuted-Statement & Community `PC-90xxx` audit)
