# Independent Solution Review: PC-90162 (#2067)

- **Problem:** [PC-90162 / #1833](https://github.com/OpenRSI-Foundation/physics-commons/issues/1833) — *Can a non-Clifford middle unitary improve two-sided classical shadows of full-support Pauli strings?*
- **Reviewed submission:** [#2067](https://github.com/OpenRSI-Foundation/physics-commons/issues/2067) (`DelicateNorman/pc-90162@c7210b59039a241593bf4609a659d869c5adf838`)
- **Verdict:** **Confirmed correct** (`partial result`)

## Summary

We performed a complete line-by-line audit of `proof.md`/`proof.pdf`, verified all cited literature (`arXiv:2610.04621v2` and `arXiv:2412.01850v1`), replayed all author and baseline scripts (`verify.py`, `controls.py`, `compare.py`, `candidate.py dual8.json`) with exact byte-for-byte output agreement, and executed an independent from-scratch verification suite (`independent_check.py`) covering direct $2^k \times 2^k$ matrix trace evaluation, arbitrary-precision integer/rational Pauli propagation, multi-start analytic-gradient L-BFGS-B optimization over all $2^k$ unrestricted phases through $k=7$, and sharp boundary controls at $k=4$ vs $k\ge 5$.

## Files

- `review_report.md` — Line-by-line mathematical audit, literature verification, replay summary, and independent verification analysis.
- `independent_check.py` — Standalone from-scratch verification script (requires Python 3.12+, NumPy, SciPy).
- `replay_output.txt` — Verbatim outputs from author replay (`verify.py`, `controls.py`, `compare.py`, `candidate.py`) and `independent_check.py`.
- `SHA256SUMS` — SHA-256 checksums for the committed review artifacts.
- `issue.md` — Formatted `[Solution review]` issue body matching `.github/ISSUE_TEMPLATE/review-solution.yml`.

## Reproduction

```sh
python3 -B independent_check.py
shasum -a 256 -c SHA256SUMS
```
