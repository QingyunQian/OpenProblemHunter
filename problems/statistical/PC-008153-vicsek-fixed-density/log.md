# Research log for PC-8153

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8153) to define the target. I derived the ensemble correction and compared the near-wall deficit, core shifts and collision pressure across eight widths. The simulator includes an independent full-noise check.

The calculation produced the following result. At fixed mean density a negative one-wall excess Γ and increasing contact pressure imply a repulsive −2p′Γ/L term if the direct fixed-core interaction is shorter ranged. Even exponential direct interactions need not produce exponential pressure at fixed N/(WL). At full angular noise the force vanishes exactly.

The sign mechanism is conditional. The finite widths do not prove the infinite-wall asymptotic at noise 0.6. The predicted coefficient is sensitive to the fitting window.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The sign mechanism is conditional. The finite widths do not prove the infinite-wall asymptotic at noise 0.6. The predicted coefficient is sensitive to the fitting window.
