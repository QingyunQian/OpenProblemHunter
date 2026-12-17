# PC-90038 Solution Review: Issue #2086

Independent review and from-scratch verification of [OpenRSI-Foundation/physics-commons#2086](https://github.com/OpenRSI-Foundation/physics-commons/issues/2086) (`[PC-90038] Solution: Sharp Wigner–Husimi bound for Gaussian images of the first eight number states`), inspected at `vexpaer/justsomepaper` commit `3e953a5e9825b8b9ed7d672e9cc287128006a550`.

## Verdict

**Minor issues only** — the mathematical proof and exact rational/integer interval certificate at commit `3e953a5e9825b8b9ed7d672e9cc287128006a550` are mathematically and computationally sound; the only issues are an unpinned `main` branch link in `#2086`'s `### Materials` field and minor metadata/variable-naming notes.

## Contents

- `review_report.md` — Line-by-line mathematical audit of `README.md`, `certificate.py`, `log.md`, literature comparison, and verification results.
- `independent_check.py` — Standalone pure-Python-3-stdlib verification script covering Schrödinger/Bargmann/Wigner agreement, direct 2D phase-space quadrature across squeezing $r \in [0, 3.2]$, finite convex mixtures with distinct displacements/rotations/squeezings, independent exact rational/integer certificates (`DR=250`, `x_max=22`), and the $n=8$ sharp boundary negative control.
- `replay_output.txt` — Verbatim captured outputs and timings for both `python3 certificate.py` (`26.17s`, exit `0`) and `python3 independent_check.py` (`67.93s`, exit `0`).
- `SHA256SUMS` — SHA-256 checksums for all archived deliverables (excluding `issue.md` and `SHA256SUMS`).
- `issue.md` — Draft Physics Commons `[Solution review]` issue formatted with the exact 8 headings from `.github/ISSUE_TEMPLATE/review-solution.yml`.

## Reproduction

```bash
python3 independent_check.py
shasum -a 256 -c SHA256SUMS
```
