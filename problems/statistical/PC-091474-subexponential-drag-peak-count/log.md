# Research record for PC-91474

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Compared the proposal's uniform count and the two frequency separation results. Reduced zero clusters to an analytic endpoint function, obtained backward propagation by controlling the sign of high-frequency derivatives, and used positive Laplace moments to force many lines on each preceding scale. Tested the derivative and polynomial identities independently.

* 2026-12-31T06:36:24Z to 2026-12-31T06:36:24Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T06:36:39Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091474/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14348)

[Zhang and Cui, proposal #14348, §§1 and 9](https://github.com/DelicateNorman/thermal-drag-peaks/blob/e5f832ed9c5c94be7616df75cebc18bbe01536fe/proof.md) for the Doppler endpoints and the exponential count based on Wronskians. [#15470](https://github.com/OpenRSI-Foundation/physics-commons/issues/15470) and [#15622](https://github.com/OpenRSI-Foundation/physics-commons/issues/15622) give sharp band results under separation hypotheses. I use their stated scopes for comparison. The physical setting is discussed by [Guo et al., Energetics of quantum vacuum friction II](https://arxiv.org/abs/2204.10886).

## Scope

This is a partial result. The constants are existential, and the sharp upper bound of $n$ strict maxima remains open. The result applies to the exact sharp-line drag with no bath cutoff, separation assumption or control on strength ratios. The global bound improves the exponential growth order in the proposal.
