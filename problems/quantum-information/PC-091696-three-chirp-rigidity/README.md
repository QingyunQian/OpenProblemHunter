# PC-91696 · Exactly 99 rays unbiased to a standard triple in dimension eleven

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Are all complete sets of mutually unbiased measurement bases in dimension eleven equivalent?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091696/)

**Partial result**

A standard triple in dimension eleven has precisely the 99 rays of the other nine standard bases as common unbiased rays. Its completion is unique. The proof uses a bidegree (4,3) rank certificate verified independently modulo 23 and 89 with the same integer algorithm.

This leaves open complete families containing no triple unitarily equivalent to a standard one. The modular calculation is a one-sided rank certificate over the complex numbers. It does not discretize vector phases.

## Reading and verification

[Derivation](submission/solution.md) · [Checks](check_output.txt) · [Log](log.md) · [Research record](trace/session.md)

[Supplementary code](rank.cpp)

Run from this directory with `g++ -std=c++17 -O3 rank.cpp -o rank && ./rank && g++ -DPRIME=89 -std=c++17 -O3 rank.cpp -o rank89 && ./rank89`.

## Prior work on this problem

None

## Sources

[Official statement for PC-91696](https://openrsi.foundation/openrsi-physics/commons/p/PC-091696/)

- [arXiv 2612.23626](https://arxiv.org/abs/2612.23626)
- [arXiv 1004.3348](https://arxiv.org/abs/1004.3348)
- [arXiv 1907.02469](https://arxiv.org/abs/1907.02469)
- [arXiv 2610.12180](https://arxiv.org/abs/2610.12180)
