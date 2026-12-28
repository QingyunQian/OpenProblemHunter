# Work log for PC-6983

27 December 2026, UTC+8. Times are approximate.

I first separated changes invisible to off-diagonal data from changes invisible to diagonal overlaps. I then retained the logarithmic window during the threshold calculation. In the marginal case retaining the full baseline height changes the edge exponent.

See the [research record](trace/README.md) and [independent checks of the main steps](checks.md).

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9690#issuecomment-8112303429). There is no derivation of (3) from the first conserved overlap for a fixed microscopic chain.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
