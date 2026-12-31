# Research record for PC-3993

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Checked the source question against frequency-resolved swapping and optical delay-buffer demonstrations. Constructed matched colour windows with compact spectral support to give a closed-form unwrapping test. Wrote a timing, false-event and confidence budget and a separate synthetic phase reconstruction using only postselected endpoint time differences.

* 2026-12-31T06:17:52Z to 2026-12-31T06:18:14Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T06:18:27Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/)

[1] [Quantum Protocols for Time Synchronisation and Distribution](https://arxiv.org/abs/2604.10243), on timing bandwidth, repeater bottlenecks and detector requirements. [Fiber-optic two-way quantum time transfer](https://doi.org/10.1103/PhysRevA.100.023849) on reciprocal delay cancellation.

[2] [Two-color Bell states heralded via entanglement swapping](https://arxiv.org/abs/1910.06506) and [frequency-resolved swapping of pulsed pairs](https://arxiv.org/abs/2102.03485). These establish the two-colour relay primitive, not this timing budget.

[3] [Fiber loop quantum buffer for photonic qubits](https://doi.org/10.1088/1367-2630/ad6703). Delay lines as photonic quantum memory. The construction below uses single-pass buffers with a prescribed readout time.

## Scope

This is a theoretical construction with simulated quantum detection records and explicit hardware tolerances. It is not an experimental report. The delay memory is fixed-time and lossy. No repeater rate advantage, asynchronous queue or uncalibrated absolute time transfer is claimed.
