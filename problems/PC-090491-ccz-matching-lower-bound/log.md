# Development notes

20 December 2026, UTC. These notes and the [event excerpts](trace/events.jsonl) cover work on PC-90491 in a longer session.

* Around 15:21, read the proposal and catalog and searched the submission history. The first strengthening used the dimension required in each partner by the restricted stabilizer columns.
* At 15:23, tested the arithmetic after strict averaging and a first exceptional-case filter. That still allowed 66 logical gates. Considered the signed Fourier matrix at slack two and read the MIT notes on ADE.
* At 15:28, enumerated nearby parameter pairs using a provisional target of 141/19. The degree and repetition tests leave 237/32 as the lower endpoint of the final sieve.
* At 15:29, the rational test found 237/32 and r at most 65. A cross-check initially expected the pair (55,136) from the wider provisional list. Its ratio 408/55 exceeds 237/32. Corrected the expected list. Both tests then passed.

The verifier covers the parameter arithmetic. The rank and root-system assertions are proved in the text.

## Original session export and reading guide

[31 timestamped original events](trace/session.jsonl) from 20 December, UTC. Each line preserves the original event time, ordinal, kind and an excerpt from the user-visible message, tool request or response. The export omits unrelated work interleaved in the session, private metadata, host identifiers, wrapper code and most third-party text. Ordinals therefore have gaps. Source responses are abbreviated to links or short excerpts. The original script and proof-writing calls are retained. The log below indexes the export retrospectively.

* 63211–63245. Read the matching and distance assumptions, checked GitHub and searched for existing length bounds.
* 63269–63275. The first script uses the two partner ranks in Section 1. It computes the least u with r + u at most 2^u − 1, reserves r + 2u matched sites, then compares three hypothetical slack rules. The third mode was exploratory. Excluding slack two universally would discard the surviving endpoint.
* 63306–63337. The ADE search, provisional rational list and classification lookup precede the final sieve. The signed Fourier bound B − F gives the Gram matrix in Section 2. Norm two and the ray multiplicity determine the graph degree tested in Section 3.
* 63341–63360. First verifier, failed assertion, inspection, correction and rerun. The change fixes the diagnostic list for a tighter threshold. The extremal ratio had already printed before the assertion.
* 63377–63393. The original proof-writing event contains the complete restriction, Gram and root-system arguments. It was recorded after the computation. Its proof payload matches [proof.md](proof.md) up to surrounding whitespace. There is no separate contemporaneous transcript of the intermediate hand derivations in this export.

The short [original index](trace/events.jsonl) reports the remote clock in some entries. The export consistently uses the session clock, which can differ by about a second.
