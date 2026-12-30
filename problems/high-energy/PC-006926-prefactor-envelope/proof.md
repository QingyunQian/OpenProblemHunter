# PC-6926 · An explicit rational pole divisor for the finite six-gluon all-plus prefactors

**Partial result.** The worked example bounds known prefactor classes. The graph-derived construction for general helicities remains an existence proposal. No independent calculation of the amplitude, coefficients, or odd-weight examples is claimed.

The earlier script checked only algebraic rewrites and homogeneity within list (2). It did not test the graph-derived divisor (1). I now give an explicit divisor of type (1) for the restricted rational family, obtained from denominator patterns rather than a graph analysis.

## Scope of the input

Take the all-plus two-loop six-gluon finite remainder convention of [Dunbar and Perkins, Eqs. 2–6](https://arxiv.org/pdf/1605.06351). Strip \(B_+=1/\prod_i\langle i,i+1\rangle\). Use the two pattern classes described below. The result is a pole bound based on these structural inputs, not a prediction of them by an uncomputed differential system.

2. For convenient access to small rational expressions, include the following elementary list first, then drop constant linear dependencies if desired. Use
\[
 B_h\,\frac{\prod_{\nu=1}^{j}\mathcal B_\nu}{s_{I_1}\cdots s_{I_k}},
 \quad 0\le k\le n-3,\qquad j=4-n-\dim B_h+2k, \tag{2}
\]
when $j$ is a nonnegative integer. Here each $\mathcal B$ is an angle or square bracket, with equal numbers of the two incidences at every leg, and $s_I=(\sum_{i\in I}p_i)^2$ is any generically nonzero subset invariant. The range in (2) uses a tree's propagator count. It is a cheap additional list, with no assertion that this count alone bounds the complexity of integrated answers. Here we only use (2) at n=6 with the stripped degree j=4+2k.



## From bracket patterns to a projective basis

Take as coordinates all twelve undotted spinor components and the first eight dotted components. Solve momentum conservation for the remaining two dotted spinors by Cramer's rule with \(t=\langle56\rangle\ne0\). Every dotted component can now be written with homogeneous numerator of degree three over t, including the first eight after multiplying by t. Thus square brackets have numerator degree six over \(t^2\), angle brackets degree two, and \(s_I=P_I/t^2\) with homogeneous degree-eight \(P_I\). Keep all fifteen pairs and ten triples containing leg 1, since complementary invariants agree. No irreducibility or coprimality is necessary.

After removing the carrier, each balanced term of (2) contains \(j/2\) square brackets, so it has the form
\[
 \frac{A_{4j}}{t^4\prod_{r=1}^k P_{I_r}},
 \qquad j=4+2k,\quad 0\le k\le3.
\]
Here the bracket numerator has degree \(4j\), and \(j-2k=4\) fixes the t power. Use the identity cover of \(\mathbb P^{20}\), with affine chart coordinates z, homogenizer u and divisor
\[
 Q=t^4\prod_I P_I^3,\qquad D=\operatorname{div}_0(Q)+8\{u=0\}.
\]
The degree of Q is 608. Multiplication by Q clears every denominator, even with repeated invariants, leaving a polynomial of degree \(4j+8(75-k)=616\). A basis of \(H^0(\mathbb P^{20},\mathcal O(D))\) viewed as rational functions in the affine chart is
\[
 z^\nu/Q,\quad \nu\in\mathbb N^{20},\quad|\nu|\le616 .
\]
Indeed multiplication by \(Qu^8\) identifies these sections with homogeneous degree-616 forms. Pull back and restore the carrier. Extra noncovariant entries may be removed by linear constraints. The basis has \(\binom{636}{20}\) elements before that step. Its size makes it unsuitable as a minimal ansatz.

## Membership, not coefficient verification

* The twelve weight-two coefficients of the two-mass-easy functions in Dunbar and Perkins (5)–(6) have the common $B_+$ times either a product of two invariants or a degree-five spinor chain divided by one angle bracket (counting any accompanying invariant in the degree). Replace $1/\langle i j\rangle$ by $[j i]/s_{ij}$. The terms then have zero net little-group degree at each leg after stripping $B_+$ and are precisely of the forms $j=4,k=0$ and $j=6,k=1$. This includes nonadjacent denominators. Logs and constants in the box convention do not introduce new prefactors.
* Use the independent rational representation in Badger, Mogull and Peraro (6.2)–(6.3). Its seven successive denominator groups have $k=3,2,1,2,2,1,0$. Each numerator is built from invariants of bracket degree two and chiral four-momentum traces of degree four, including sums expanded by linearity. These are individually little-group neutral. The bracket degrees are respectively $10,8,6,8,8,6,4$. Hence every term, including the reversed and cyclic images, lies in (2). These two parts exhaust the finite all-plus remainder in this convention, up to possible convention-dependent constants multiplying the rational one-loop amplitude which has the same $k=0$ form.


The twelve substitutions in verify.py use the same coefficient function on both sides. They test denominator clearing and little-group rescaling only. A wrong coefficient with the same weight can pass. The pole count in basis.py is separate. Neither script checks an independent numerical amplitude.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006926/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14065#issuecomment-8209179303) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/f3e6735af2542b018dccacbc5b9963e242f5e802/problems/high-energy/PC-006926-prefactor-envelope) · [Sources and checks](README.md)
