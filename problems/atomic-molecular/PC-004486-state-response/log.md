# Research log for PC-4486

## Research and verification record

2026-12-28 UTC

- 08:04–08:06. Consulted the original multimode treatment and open Dicke background. Retained both photon quadratures and included the vacuum force spectrum. A static-only elimination would omit heating. Selected the standing-wave pair projection to make the statistical comparison testable.
- 10:12–10:15. Remote execution attempts timed out before a calculation returned. Wrote the thermodynamic saddle argument and specified the projection, cutoff and thermalization conditions.
- 10:19:35. Remote single-thread standard-library Python 3 execution, with this script first in a batch of two independent scripts, exited 0. Reproduce separately with `python3 verify.py`. Selected output follows.

      cutoff 1.0 tau -1.487379899 dis 0.192412340 ord 0.978360572 jump 1.956721145
      cutoff 10000000.0 tau -2.030809851 dis 0.200799893 ord 1.059121157 jump 2.118242314
      loss 30.0 T 225.25 scale 7.9410229e-05 pump 21.2266728
      loss 100.0 T 2500.25 scale 0.000395144134 pump 70.7416988

The independent 800-point equation-of-state integral had absolute residual below 2e-6 for every reported root. These figures check the projected free energy. No full microscopic cavity simulation was performed.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The prediction assumes a thermalized low-frequency pair-channel shell and a surviving condensate. Mode-dependent temperatures and omitted resonant vertices are outside this treatment.
