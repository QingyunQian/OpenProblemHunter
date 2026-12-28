# Research log for PC-4002

## Public research record

2026-12-28 UTC

- 10:39–10:42. Read PC-004002, the roadmap spin discussion, HCl geometry and core data, and screening and ZORA references. The conference page did not load. Implemented one frozen two-center potential, without introducing a fitted spin splitting. Used angular spinors and common conormal matching on both sides of a sphere.
- 10:42:24. Initial remote CPU bound-state calculation gave 1.63772 eV. Removing H restored the upper multiplet degeneracy. The 49.69 meV molecular-field splitting falls short of the experimental scale.
- 10:43:04. Added continuum strength, absorbing flux, radius invariance and pulse-propagation checks.
- 10:43:26. Final single-thread NumPy rerun additionally varied the screening radius. Exit 0. Excerpts from `python3 verify.py` follow.

      CN inner probabilities 0.6690425040354482 0.24725776510383715 norm 1.0
      response 4 2700 100.0 0.5 strength [0.00625684 0.00698455] gap tests [-7.60370815 -7.54443544]
      response 4 2700 100.0 1.5 strength [0.00556354] gap tests [-7.54260917]
      screening multiplier 0.95 centroid gap 1.5325407223220144
      screening multiplier 1.05 centroid gap 1.7365136165044883

The last two runs are sensitivity checks only. The model sensitivity exceeds the numerical changes under mesh refinement.

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

This is a frozen-spectator active-electron benchmark. The smaller molecular-field splitting is underestimated at 49.7 versus 80–85 meV. The centroid agreement is sensitive to screening.
