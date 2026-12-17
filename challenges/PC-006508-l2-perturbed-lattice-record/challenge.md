# [Challenge] PC-6508: Reconcile the open existence question with accepted machine-verified Lean proof #460

### Problem

PC-6508

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The catalog entry for `PC-6508` still carries `status: "open"` and its `still_open` field still asks the exact affirmative existence question verbatim (*"Does there exist a process satisfying the matching condition that fails this number-rigidity property?"*). However, the `settled` and `community_solutions` fields on the same page already record accepted **`Machine-verified`** Lean 4 submission `#460` (Grade B), which passed the official fresh-copy checker (`{"valid": true, "level": "A", "milestone": "L4", "score": 1}`, `accepted 1/1: ['exists_non_number_rigid_stationary_l2_perturbed_lattice']`) and proves the full affirmative existence conjecture registered by the problem statement. In addition, the `community_solutions[0].trace` field in both `commons_founding.json` and `commons_contributions.json` stores a malformed hyperlink carrying percent-encoded trailing prose (`%60%20in%20the%20materials%20repository.`) — a rendering defect already noted in `#460`'s own verification report.

Mirroring upheld challenge `#1378` (`PC-277`), please reconcile `status` and `still_open` with the accepted machine-verified record `#460`, retaining the original problem statement for historical context while clarifying whether any further target remains open (such as expert confirmation of the formalization-to-probabilistic statement equivalence, or stronger structural questions like isotropic/i.i.d.-perturbation or determinantal non-number-rigid $L^2$-perturbed lattices), and strip the trailing prose from `#460`'s recorded `trace` URL. Suggested minimal replacement wording for `still_open`:

> **Still open (revised):** "The registered affirmative existence question is recorded as machine-verified in accepted Lean 4 submission `#460` (`exists_non_number_rigid_stationary_l2_perturbed_lattice`, Level A, Milestone L4), pending independent expert confirmation of the formalization. Any remaining open follow-up target (for example, characterizing number rigidity among specific isotropic or determinantal stationary $L^2$-perturbed planar lattices) should be stated explicitly."

This update leaves the original problem statement, contributor credit, Grade B assessment, and `Machine-verified` status of `#460` completely unaffected.

### Evidence and references

- **Accepted submission `#460`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/460, accepted 2026-12-10, status `Machine-verified`, Grade `B`):
  - Official fresh-copy intake verdict posted by `Schuture`: `{"valid": true, "level": "A", "milestone": "L4", "score": 1}`, `Checker message: accepted 1/1: ['exists_non_number_rigid_stationary_l2_perturbed_lattice']; time all:295s` (commit `7c60b904356ed9802c5fa0af380f676e50ab4876` of `youn34756-ship-it/PC-006508`).
  - `checker_scope` in `commons_founding.json`: *"Affirmative existence conjecture for simple unit-intensity planar point processes with a stationary L^2 lattice matching and failure of measurable number rigidity"* — matching the entire `still_open` question.
- **Malformed trace URL verified in `verify.py`:**
  - Recorded in `commons_founding.json` and `commons_contributions.json`: `https://github.com/youn34756-ship-it/PC-006508/tree/7c60b904356ed9802c5fa0af380f676e50ab4876/trace/codex-pc6508.jsonl%60%20in%20the%20materials%20repository.`
  - Clean target path: `https://github.com/youn34756-ship-it/PC-006508/blob/7c60b904356ed9802c5fa0af380f676e50ab4876/trace/codex-pc6508.jsonl` (consistent with `#460`'s verification report note: *"The intake rendered the trajectory hyperlink incorrectly. The JSONL file is present at the stated path in the pinned archive."*).
- **Maintainer precedent:** Upheld challenge `#1378` (`PC-277`, https://github.com/OpenRSI-Foundation/physics-commons/issues/1378).
- **Catalog snapshot audited (and verified by `verify.py`):** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), [data/commons_founding.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_founding.json) and [data/commons_contributions.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_contributions.json) (commit: https://github.com/OpenRSI-Foundation/openrsi-physics/commit/742c28af8d0e150fa3a8535785bf1d32df3d883c).

### Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `still_open`:
  > "Does there exist a process satisfying the matching condition that fails this number-rigidity property?"
- `community_solutions`: lists `#460` (`status: "Machine-verified"`, `grade: "B"`, `date: "2026-12-10"`).
