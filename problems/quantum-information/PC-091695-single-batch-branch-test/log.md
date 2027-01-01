# Development log · PC-91695

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091695/)

Equivalence at the specified 1/100 cap to finite quadratic tests on pure stabilizer states, and a proof of optimality at an explicit smaller cap simultaneously for every finite spread.

- 2027-01-01 18:37:13 UTC · Literature search and source inspection
- 2027-01-01 18:45:56 UTC · Fixed-cap criterion
- 2027-01-01 18:46:11 UTC · Remote CPU check · test.py
- 2027-01-01 18:46:22 UTC · Execution output · python3 test.py
- 2027-01-01 18:47:35 UTC · Endpoint strictness and cap check
- 2027-01-01 18:47:35 UTC · Manuscript and verification notes
- 2027-01-01 18:48:44 UTC · Prepublication check
- 2027-01-01 18:48:58 UTC · Final scope review

Verified all 32,768 accepted/rejected pattern decisions, the elementary coefficient overestimates, and four exact rational comparisons with the benchmark formula. This is not an exhaustive stabilizer search.

The finite quadratic family at 1/100 is not enumerated. The small-cap theorem uses the cubic branch classification specified in the problem.

[Detailed session extract](trace/session.md)
