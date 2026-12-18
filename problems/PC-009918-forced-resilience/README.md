# Joint forcing, an observable resilience bracket and a limit on warning (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-9918](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9918) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result.** For a resolved scalar slow variable under joint forcing, gives (1) the exact recovery/distance/barrier relations on a scalar quadratic fold (explaining when a rate trend can mislead), (2) a finite-observation bracketing procedure with an explicit abstention test, and (3) a non-identifiability counterexample showing why local in-basin data alone cannot identify a remote basin edge.

**Explicit scope and relation to `arXiv:2606.13921`.** Distance and barrier brackets require drift records at the target joint forcing $u_*$ spanning the **entire** search interval (including near and beyond the unstable repeller), known Lipschitz constants $(L_x, L_u)$, and a known drift-bias bound $e$ (or else a known quadratic normal form); the exact rate-tracking condition covers only the scalar quadratic fold. Consistent with the fold scaling laws of **Gamot & Van Dooren (`arXiv:2606.13921`)** ($D = r/b$, $H = r^3/(6b^2)$ near a regular transverse fold where curvature $b$ stays bounded), purely in-basin climate records that do not visit the repeller cannot certify distance or barrier changes without an externally justified normal form, so the diagnostic must abstain.

## Sources and relation to previous results

No earlier submission found on PC-9918. Builds on:
- T. Gamot and T. J. M. Van Dooren, *An analytical framework to unify ecological and engineering resilience near critical transitions*, [arXiv:2606.13921](https://arxiv.org/abs/2606.13921).
- [Resilience and tipping background](https://www.nature.com/articles/s41586-009-1607-y), [critical transitions review](https://arxiv.org/abs/1901.03657).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision relabeled the submission as a partial result, stated all observability/Lipschitz/normal-form assumptions upfront, and added explicit discussion of `arXiv:2606.13921` and in-basin climate records.

Run `python3 -O check.py` with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
