# Prior work and scope

- [Physics Commons PC-14362](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14362), official founding entry. The all-state GitHub issue search including this number gave no matches.
- [Sweet and Ott, Fractal dimension of higher-dimensional chaotic repellors](https://arxiv.org/pdf/nlin/0003014), motivation and the status of perturbative typicality.
- [Falconer and Miao, Local dimensions of measures on self-affine sets](https://arxiv.org/abs/1105.2411), generic fixed-matrix and almost self-affine theory. We use the classical translation averaging idea. Here the product changes with the unstable base and its history, the terminal base is distributed differently from the invariant base, and translations are reused by branch.
- [Feng and Simon, Dimension estimates for C¹ iterated function systems and repellers, Part II](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/34163E66F27D5DA633DDC8662EF776DA/S0143385721000924a.pdf/dimension-estimates-for-c1-iterated-function-systems-and-repellers-part-ii.pdf), related nonlinear IFS transversality results.

The proof invokes the standard multiplicative ergodic theorem for an invertible bounded matrix cocycle over a Bernoulli shift. The additional steps compare the stationary and terminal products, treat a continuum of correlated fiber systems, and recombine conditional entropies. This is a partial result on a smooth skew class. It does not assert typicality among all smooth maps. Run `python3 -I verify.py` to check the explicit two-rate example exactly.
