# Development notes

20 December 2026, UTC. These notes and the [event excerpts](trace/events.jsonl) cover work on PC-90491 in a longer session.

* Around 15:21, read the proposal and catalog and searched the submission history. The first strengthening used the dimension required in each partner by the restricted stabilizer columns.
* At 15:23, tested the arithmetic after strict averaging and a first exceptional-case filter. That still allowed 66 logical gates. Considered the signed Fourier matrix at slack two and read the MIT notes on ADE.
* At 15:28, enumerated nearby parameter pairs using a provisional target of 141/19. The degree and repetition tests leave 237/32 as the lower endpoint of the final sieve.
* At 15:29, the rational test found 237/32 and r at most 65. A cross-check initially expected the pair (55,136) from the wider provisional list. Its ratio 408/55 exceeds 237/32. Corrected the expected list. Both tests then passed.

The verifier covers the parameter arithmetic. The rank and root-system assertions are proved in the text.
