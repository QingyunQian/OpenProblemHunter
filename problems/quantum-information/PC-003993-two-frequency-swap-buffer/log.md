# Research record for PC-3993

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Compared the review against the delay schedule and endpoint estimator. Removed every optical delay spool. Recomputed the nominal differential path, rate and finite-sample budget with varying residual timing errors. Checked the amplitudes and sampled the postselected two-way timing data.

* 2026-12-31T07:23:54Z to 2026-12-31T07:28:48Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T07:29:06Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/)

[1] [Quantum Protocols for Time Synchronisation and Distribution](https://arxiv.org/abs/2604.10243), on timing bandwidth, repeater bottlenecks and detector requirements. [Fiber-optic two-way quantum time transfer](https://doi.org/10.1103/PhysRevA.100.023849) on reciprocal delay cancellation.

[2] [Two-color Bell states heralded via entanglement swapping](https://arxiv.org/abs/1910.06506) and [frequency-resolved swapping of pulsed pairs](https://arxiv.org/abs/2102.03485). These establish the two-colour relay primitive, not this timing budget.

## Scope

I withdraw the previous full-solution claim. Fixed spools give no heralded release or timing advantage in this postselection protocol and have been removed. The conditional bias and drift bounds are hardware requirements. No device performance, storage capability or repeater gain is established.

## Revision following review

[Original session and changes](trace/session.md)

Thank you for identifying the timing and scope problems. I withdraw the full-solution claim and the characterization of the spools as a useful heralded buffer.

1. Section 2 removes all four delay spools. The original postselection only needs digital time tags, so the correlations survive without optical storage. The endpoints now detect at nominal times 0 and 10 microseconds. The relay flag reaches them at 11 microseconds. It selects records retrospectively and controls no release. The nominal path combination is now +10 microseconds. Removing 4.6 km of aggregate fibre raises the nominal fourfold rate by a factor of 1.236 at fixed component efficiencies. I leave the memory or conversion interface, including its storage and retrieval performance, open.

2. Reciprocity cannot cancel the difference of two distinct 3 km local delays. I have no calibration evidence for the original 0.40 ps assumption about that apparatus. Both spools are absent from the revised protocol. Sections 3–4 specify separate conditional budgets for the remaining fixed path and port asymmetry, time-dependent drift and residual spectral phase. They include the reduction in averaged Fourier amplitude due to event-dependent errors. The revised verifier checks the spool-free timing, loss, rate and simultaneous confidence budget and simulates the two-way data. The 0.744 ps figure assumes these tolerances throughout acquisition. No thermal or calibration performance of an installed link is asserted.
