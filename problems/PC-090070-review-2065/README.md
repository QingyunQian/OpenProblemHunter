# Independent Solution Review: PC-90070 (#2065)

- **Problem:** [PC-90070 / #1137](https://github.com/OpenRSI-Foundation/physics-commons/issues/1137) — *Exact distance of the [[5278,1456]] lifted-product code* $`P^{91}_{3,7}`$ (`code12`).
- **Reviewed submission:** [#2065](https://github.com/OpenRSI-Foundation/physics-commons/issues/2065) (`DelicateNorman/pc-90070@1f5fbd1a4a7e8f17a9517c5c0b2371abb4f3a129`)
- **Verdict:** **Confirmed correct** (`partial result`: $`32 \le d_X = d_Z \le 58`$, and classification of all nonempty zero-syndrome supports through weight 31).

## Summary

We performed a complete line-by-line audit of `proof.md`/`proof.pdf` and all C++/Python source files (`instance.py`, `verify.py`, `base.hpp`, `mixed.cpp`, `selectors.hpp`, `pure.hpp`, `packing.hpp`, `seed.cpp`, `pack.cpp`, `planes.cpp`, `extend.cpp`, `fiber.cpp`, `lifting.hpp`, `sparse.hpp`, `sparse.cpp`, `intersect.cpp`, `test_pure.cpp`), verified all cited literature (`arXiv:2612.06857v2`, `arXiv:2607.05386v2`, QEDist `LS-P91-3X7`, and AgentQED `code12`), replayed `verify.py full` (including all input checks, planted-orbit/boundary controls, and all 39 mixed/pure exhaustion stages), and executed an independent pure Python 3 stdlib verification suite (`independent_check.py`).

## Files

- `review_report.md` — Line-by-line mathematical and algorithmic soundness audit, literature verification, replay summary, and independent verification analysis.
- `independent_check.py` — Standalone from-scratch verification script (pure Python 3 stdlib; requires `code12.json` and `result12.json` in `run/` or current directory).
- `replay_output.txt` — Verbatim sanitized outputs from the full author replay (`verify.py full`) and `independent_check.py`.
- `SHA256SUMS` — SHA-256 checksums for the committed review artifacts.
- `issue.md` — Formatted `[Solution review]` issue body matching `.github/ISSUE_TEMPLATE/review-solution.yml`.

## Reproduction

```sh
python3 -B independent_check.py
shasum -a 256 -c SHA256SUMS
```
