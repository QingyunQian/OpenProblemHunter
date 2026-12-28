# Work log for PC-90949

27 December 2026, UTC+8. Times are approximate.

Derived the boundary data from the source Hessian, checked the weight on a convex meridian and combined it with the quadratic off-diagonal commutator and the centered radius multiplier.

See the [research record](trace/README.md) and [independent checks of the main steps](checks.md).

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10019#issuecomment-8116988144). Excludes close lines even for arbitrarily large internal size and bodies far from the ball. The meridian estimate forces weighted normal-data correlation above one half.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
