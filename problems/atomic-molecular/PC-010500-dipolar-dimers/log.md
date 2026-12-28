# Research log for PC-10500

## Public derivation and checks

2026-12-28 UTC

- 10:19–10:21. Read PC-010500 and searched the uniform, plaquette and short-range literature. The two-body calculation alone would not control phase separation. Added a fixed-coordinate bound with cut edges and estimated the lost boundary energy by exponential decay.
- 10:21:11. Standard-library Python 3 remote one-thread run exited 0. Excerpts from `python3 verify.py` follow.

      gap 0.08080582618 tail ratio 4.950383165e-05 small-separation margin 2.44478835e-05
      second-order binding coefficient 117.28847656910801 inverse mass/t^2 29.322119142277003
      t 0.002 binding correction/t^2 117.129463322
      t 0.001 binding correction/t^2 117.248617633
      t 0.0005 binding correction/t^2 117.278505205

- Compared relative-coordinate radii 6 and 8 and checked the perturbative curvature. The larger hoppings in the convergence check test two-body physics only. They do not satisfy the conservative sufficient inequalities for all particle numbers. The thermodynamic plateau is an effective-theory prediction, without a finite-density many-body simulation.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The threshold bound is microscopic. The long-distance condensate prediction uses dilute effective theory and is not a nonperturbative proof of order at finite filling.
