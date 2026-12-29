# PC-14442 · Complexity-one systems classified by reduced orbit data and abelian cohomology

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014442/) · **Full solution**

The classifier uses the orbit space of dimension $n+1$, a quotient atlas of linear slice models, and the partition into components of joint levels. A scalar-function certificate checks realizability of that partition and the Williamson condition. Its numerical values play no part in the equivalence test. On the quotient the remaining unknowns are angular functions satisfying equation (3) and a specified smoothness test at isotropy orbits. The obstruction is in degree two of an explicitly defined abelian sheaf. When it vanishes, realizations over a marking form a degree-one torsor. The comparison law includes the affine action of changes of marking.

This is a functional classification with a range theorem, allowing infinite data and smooth extension tests. It covers both point and surface reductions, with no connectedness assumption on joint fibers. The marked example exhibits a continuous residual parameter modulo integers. [An exact check](verify.py) verifies the shear in that example.

## Sources

- [Palmer's discussion of complexity one](https://arxiv.org/pdf/2510.05337#page=73) for the classification question and [the connectedness problem](https://arxiv.org/abs/2402.05814) for the separate issue of disconnected levels.
- The Hamiltonian orbit normal form of Marle and Guillemin–Sternberg is used in the torus form (1)–(2). [Karshon and Tolman](https://arxiv.org/abs/1109.6873) and [their work on complexity-one quotients](https://www.intlpress.com/site/pub/files/_fulltext/journals/jsg/2004/0002/0001/JSG-2004-0002-0001-a002.pdf) give relevant local models and classification of the underlying tall actions. The present construction keeps the partition and compares prescribed quotient maps symplectically.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
