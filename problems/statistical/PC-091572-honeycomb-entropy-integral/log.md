# Research record for PC-91572

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

I checked the official card and proposal, searched for recent exact formulas, and read the path-tree moment argument and McBee's finite bounds. Factoring the logarithm on the squared spectral interval gave a ratio of one half. I translated the moments to unrestricted four-letter words with explicit arithmetic tests. A first-return implementation checked the first fifteen coefficients. To give an integral with fixed syntax I then used a bounded-sum representation and a dyadic change of variables.

* 2026-12-31T08:52:37Z to 2026-12-31T08:52:38Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T08:53:06Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091572/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738)

M. Abért, P. Csikvári and T. Hubai, [Matching measure, Benjamini–Schramm convergence and the monomer–dimer free energy](https://arxiv.org/pdf/1405.6740), for the path-tree moment method. The [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738) and J. McBee's [numerical bounds](https://zenodo.org/records/25643882/files/mcbee-2026-honeycomb-monomer-dimer-entropy.pdf) distinguish finite enclosures from the evaluation requested here. For arithmetic representations of bounded sums see [Elementary Recursive Function](https://mathworld.wolfram.com/ElementaryRecursiveFunction.html) and the digit-counting method of M. Prunescu and L. Sauras-Altuzarra, [On the representation of number-theoretic functions by arithmetic terms](https://arxiv.org/abs/2407.12928). The solution gives all the required identities explicitly.

## Scope

The integral uses oscillatory elementary functions to implement integer arithmetic. It is a formal analytic evaluation of the kind allowed by the statement, with very large intermediate quantities. The series is the more practical of the two formulas. I make no efficiency claim for the elementary integral or improvement to the reported high-precision numerical enclosures.

## Revision · 2027-01-01 06:24:33 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15854#issuecomment-8250699873)

Separated the convergent coefficient formula from its formal dyadic encoding and withdrew the limit-free claim.

Explicit convergent series and formal integral encoding. A limit-free evaluation eliminating the growing word sums remains open.
