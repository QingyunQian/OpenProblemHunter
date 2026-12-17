# [Challenge] PC-25: Reconcile the open compactness question with the two accepted machine-verified Lean proofs

### Problem

PC-25

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The catalog entry for `PC-25` still carries `status: "open"` and its `still_open` field still directs solvers to prove the full conjecture (*"does every such isotropic equilibrium satisfy $2m(r)/r < 1/2$ for all $r > 0$, sharpening Andreasson's general spherical steady-state bound $2m(r)/r < 8/9$?"*). Yet the `settled` and `community_solutions` fields on the exact same page already record **two independent accepted `Machine-verified` Lean 4 submissions** — `#132` (Grade B) and `#144` (Grade C) — both of which passed the full registered `Lean statement` checker (`{"valid": true, "level": "A", "milestone": "L4", "score": 1}`, `accepted 1/1: ['isotropic_compactness_lt_half']`) proving $2m(r)/r < 1/2$ for every regular static spherical isotropic Einstein–Vlasov steady state in the frozen class and every $r > 0$. Exactly as in upheld challenge `#1378` (`PC-277`), leaving `status: "open"` and an unmodified `still_open` prompt contradicts the accepted machine-verified record on the same listing.

Please reconcile the catalog status, settled summary, and `still_open` text with accepted submissions `#132` and `#144`, retaining the original problem statement for historical context and specifying what (if anything) remains open beyond the verified formalization (such as expert review of the formalization-to-physics bridge, or determining the sharp supremum of $2m(r)/r$ below `#132`'s barrier $0.498647$). Suggested minimal replacement wording for `still_open`:

> **Still open (revised):** "The registered isotropic compactness bound $2m(r)/r < 1/2$ for all $r > 0$ is recorded as machine-verified in accepted Lean 4 submissions `#132` (barrier $2m(r)/r \le 0.498647$) and `#144` (996-edge rational trapping certificate), pending independent expert confirmation of the formalization-to-physics equivalence. Any remaining open target should be stated explicitly (for example, determining the sharp supremum of $2m(r)/r$ over isotropic Einstein–Vlasov equilibria or extending the bound beyond the frozen steady-state class)."

This update preserves the original problem statement, contributor credits, verification grades, and `Machine-verified` status of both `#132` and `#144`.

### Evidence and references

- **Accepted submission `#132`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/132, accepted 2026-12-04, status `Machine-verified`, Grade `B`):
  - Official fresh-copy intake verdict posted by `Schuture`: `{"valid": true, "level": "A", "milestone": "L4", "score": 1}`, `Checker message: accepted 1/1: ['isotropic_compactness_lt_half']; time all:381s` (commit `308195d52be55764feeacd4b3cdb4c16c7231f67` of `gaiapunk/ATUF-Public`, `research/openrsi/pc-25`).
  - Verification report recorded in `commons_founding.json` confirms the submission establishes $2m(r)/r \le 0.498647 < 1/2$ for the full frozen measurable-profile class (improving OpenRSI D38's continuous-profile bound $0.49963$).
- **Accepted submission `#144`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/144, accepted 2026-12-04, status `Machine-verified`, Grade `C`):
  - Official fresh-copy intake verdict posted by `Schuture`: `{"valid": true, "level": "A", "milestone": "L4", "score": 1}`, `Checker message: accepted 1/1: ['isotropic_compactness_lt_half']; time all:554s` (commit `03bea01aa752bf9a305ef8f55cbc185ac96a79dc` of `youn34756-ship-it/PC-289-F12`, `PC-000025/official`).
- **Maintainer precedent:** Upheld challenge `#1378` (`PC-277`, https://github.com/OpenRSI-Foundation/physics-commons/issues/1378), upheld because `still_open` continued directing new work to targets already recorded on the same page as `Machine-verified` at Level A / Milestone L4.
- **Catalog snapshot audited (and verified by `verify.py`):** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), [data/commons_founding.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_founding.json) and [data/commons_contributions.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_contributions.json) (commit: https://github.com/OpenRSI-Foundation/openrsi-physics/commit/742c28af8d0e150fa3a8535785bf1d32df3d883c).

### Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `checker`: `"Lean statement"`
- `still_open`:
  > "With areal radius r and enclosed mass m(r) = 4*pi * int_0^r rho(s) s^2 ds appearing in g_rr = (1 - 2m(r)/r)^(-1), does every such isotropic equilibrium satisfy 2m(r)/r < 1/2 for all r > 0, sharpening Andreasson's general spherical steady-state bound 2m(r)/r < 8/9?"
- `community_solutions`: lists both `#144` (`status: "Machine-verified"`, `grade: "C"`) and `#132` (`status: "Machine-verified"`, `grade: "B"`).
