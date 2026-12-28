# Research log for PC-15726

## Public research record

2026-12-28 UTC

- 08:01–08:02. Read the founding problem and arXiv:2306.09075, including the finite-density statement at p. 29, the two Gaussian potentials and the equal-range example. Checked related single-impurity and mixture-collapse work. Chose the original unprojected interaction, with no direct impurity interaction.
- 08:02–08:04. Derived the compact trial state, positive kernel lower bound and exclusion correction. Added a check for both loading regimes and the stability threshold. The first remote host was unavailable.
- 08:04:20. Remote single-thread Python 3, 1,000 configurations passed, but an asymptotic assertion at log2 N = 192 failed because the finite-size excess was still around 8e-9. Extended the sequence to 240 keeping the tolerance.
- 08:04:48. Remote rerun exited 0. Extracts from `python3 verify.py` (staged under a job-specific filename):

      checks 1000 boson cap active 510
      log2 N 48 upper/N^2 -1.361039868 rescaled excess 35.573793888
      log2 N 240 upper/N^2 -1.500000000 rescaled excess 35.608886719

These are algebra and scaling checks of a trial bound, not a many-body numerical solution. At the largest sizes the rescaled difference loses floating-point precision. The result relies on the inequalities in the proof.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

This answers the equilibrium question in a specified microscopic model. It does not decide the phase diagram of a gas with a stabilizing core or a metastability constraint.
