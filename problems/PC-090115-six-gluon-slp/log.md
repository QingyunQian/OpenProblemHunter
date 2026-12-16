# PC-90115 development log

The starting point was the accepted revision of [#1108](https://github.com/OpenRSI-Foundation/physics-commons/issues/1108). I used its stricter 42/48 primary counts and reviewed the maintainer's earlier cancellation and denominator-factorization comments. The [benchmark version](https://github.com/radiatus-generis/six-gluon-amplitude-slp/tree/d9de6e4b5b86f9752d3da2d39a85850bb1c0368d) was fixed throughout.

1. Replayed the two challenger DAGs and inspected their multiplication nodes. The first used seven distinct diagonal products for three massless channels. Searching subsets of the fifteen diagonals alone failed to improve this count.
2. Regrouped the existing denominator factors into cross products. Added pairwise diagonal sums and differences to the search dictionary. A six-generator candidate appeared. The search used numerical ranks only for discovery.
3. Derived the row identities in [README.md](README.md), cleared the factors of two by a common final addition and wrote [generate.py](generate.py). There are no tuned constants, dropped outputs or changes to the scoring code.
4. Ran the unmodified default checker, a second run with five specified primes and a different seed, and the nine upstream unit tests. A separate clean extraction reproduced the JSON byte for byte and passed the default-prime replay with seed 27049.
5. Checked both DAGs symbolically using [audit.py](audit.py). This supplies a proof independent of floating-point rank decisions and random primes.

OpenAI Codex (GPT-6) assisted with the search, algebra, code, tests and writing. The [selected trajectory](trace/events.md) includes unsuccessful trials, exact scripts and outputs. This is a partial result on the minimum-cost problem.
