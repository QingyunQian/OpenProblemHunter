# PC-90091 · Verification record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Selected events from 2026-12-29, UTC. The work used OpenAI GPT-6 in Codex with delegated research and remote Linux CPU computation. The [selected event summaries](trace/events.jsonl) are an abbreviated, manually prepared trajectory. They omit infrastructure identifiers, intermediate code versions and unrelated tasks.

- 03:04–03:14. Checked the previous bound and the status of earlier searches. Tested branching priorities and stabilizer chains on small caps. These exploratory timings did not establish a new unrestricted distance bound.
- 03:16–03:21. Constructed the prime-order quotients from the original check lists. Computed the projection and transfer ranks. Tested the separate producer and consumer on quotient matrices. Verified the weight-18 exclusion in the 360-qubit quotient and checked the projection labels.
- 03:22–03:33. Ran the larger quotient exclusions and found a weight-60 periodic witness from the 360-qubit quotient. All three two-sheet quotients passed through weight 28. The original run took approximately 406 CPU seconds for the larger cases on one core.
- 03:26–03:28. Tested the short-support lift criterion on the 270-qubit base. Some short stabilizers did not admit a lift of the prescribed kind. Retained these cases and compared them against the enumerated base logicals.
- 03:34–03:41. Extended the base enumeration through weight 18 and tested all compatible triples through original weight 50. An exploratory assertion had included pairs with a weight-six difference in a test designed for at most one additional full fiber. These belong to the admissible-lift exclusion. The final pair generation uses the two disjoint covering cases in the proof. The corrected run gave zero feasible triples. Computed small stabilizer lifts for the odd-fiber criterion.
- From 03:46. Rebuilt the pinned producer and consumer in an isolated directory. Repeated the two short-support searches and the detector calculation. Reran the independent proof consumer on the saved decision files. The [result record](record.txt) contains the counts and digests. The old full-size decision streams are unnecessary.

The two quotient search programs use distinct implementations but share the input and mathematical reductions. The new base enumeration is a separate exhaustive program with Python checks, without an independent coverage certificate. None of these computations is formally verified. The unrestricted distance remains open.
