# Research record for PC-91541

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

Reviewed the disk prescription in (8)–(11) and the scope of the interacting milestone. Examined the distinction between virtual insertion on a ket and on a bra. Derived two separate boundary substitutions using the mixed covariance with the ground projection removed. Checked the identities on three Bell links with a complex filter. The first script used structural equality without expanding complex products and failed. A direct simplification pass was slow. The exact test expands the same matrices early and computes covariance by subtracting the rank-one term after contraction. The example in the proof uses a separate diagonal filter so that its gap and the presence of correlations at all distances can both be certified analytically.

* 2026-12-31T02:59:08Z to 2026-12-31T02:59:12Z UTC · [scope](trajectory/scope.txt)
* 2026-12-31T03:00:13Z to 2026-12-31T03:00:47Z UTC · [trial](trajectory/trial.txt)
* 2026-12-31T03:00:57Z to 2026-12-31T03:06:20Z UTC · [slow](trajectory/slow.txt)
* 2026-12-31T03:05:26Z to 2026-12-31T03:05:29Z UTC · [exact](trajectory/exact.txt)
* 2026-12-31T03:06:25Z to 2026-12-31T03:06:29Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T03:07:17Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091541/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5251)

[Problem and milestones](https://github.com/OpenRSI-Foundation/physics-commons/issues/5251). [Bachmann, Du and Fraas](https://arxiv.org/abs/2610.21172) for the free-fermion context. [Zhang, Levin and Bachmann](https://arxiv.org/pdf/2107.10316), Fig. 2 and (8)–(11), for the strings and pump prescription. [Nachtergaele and Sims](https://arxiv.org/pdf/math-ph/0506030) for Lieb–Robinson locality. [PEPS symmetry and canonical forms](https://arxiv.org/pdf/0908.1674) for background on virtual symmetries. The charge decomposition used here is derived in the text.

## Scope

This proves the interacting-class milestone. The paper gives a noncommuting spin family with a direct full-space gap proof. The general frustration-free conjecture, including arbitrary unique ground states, remains open.
