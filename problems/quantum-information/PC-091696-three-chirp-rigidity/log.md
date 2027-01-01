# Development log · PC-91696

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091696/)

Classify every individual common unbiased vector, with unrestricted phases, for any three bases from the standard family. This rules out every inequivalent complete family containing even one such triple up to equivalence.

- 2027-01-01 19:11:29 UTC · Literature search and source inspection
- 2027-01-01 19:14:10 UTC · Primary source terms
- 2027-01-01 19:14:32 UTC · Remote CPU check · rank.cpp
- 2027-01-01 19:15:00 UTC · Execution output · g++ -std=c++17 -O3 rank.cpp -o rank && ./rank
- 2027-01-01 19:15:12 UTC · Remote CPU check · rank.cpp
- 2027-01-01 19:15:48 UTC · Execution output · g++ -std=c++17 -O3 rank.cpp -o rank && ./rank && g++ -DPRIME=89 -std=c++17 -O3 rank.cpp -o rank89 && ./rank89
- 2027-01-01 19:16:31 UTC · Manuscript and verification notes
- 2027-01-01 19:17:15 UTC · Prepublication check
- 2027-01-01 19:17:15 UTC · Final scope review

Remote CPU execution of rank.cpp returned 225 at (3,3) and nine per weight at (4,3) using both moduli. Either final rank suffices. Analytic interpolation checks the opposite dimension bound and proves that no additional complex ray can occur.

This leaves open complete families containing no triple unitarily equivalent to a standard one. The modular calculation is a one-sided rank certificate over the complex numbers. It does not discretize vector phases.

[Detailed session extract](trace/session.md)
