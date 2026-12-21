# A rational series for the all-POVM isotropic Bell threshold with a uniform stopping rule

Qingyun Qian and Huai-Ming Yu

Let $v_*(d)$ be the largest visibility in PC-8711. Here is one exact function of $d$, using only integer operations and a uniformly convergent sum. It gives certified digits at a prescribed precision. The size bound is for decidability of separated instances, not numerical efficiency.

## Priority and a smaller precision grid

Finite measurement menus, lower bounds by contraction and convergence are inherited from [Hirsch et al., Lemma 2 and Appendix F, Lemma 3](https://arxiv.org/pdf/1512.00262v2). Testing positivity on a finite set of pure directions to form an outer POVM polytope is also prior work, see [Oszmaniec et al., Eqs. 63–67 and p. 16](https://arxiv.org/pdf/1609.06139v2). The quantitative point here is an explicit rational discretization for every dimension with a specified bit-precision target. The same outer game controls both endpoints by a scalar change in the visibility. We give a smaller grid below. The original menu remains valid.

**Coordinate charts.** For any $m\ge1$ set
$$
 R=\left\lceil\sqrt{d(d-1)2^m}\right\rceil,\qquad
 \gamma=(d-1)/(2R^2),\qquad s'=1-d\gamma .
$$
Replace the old positivity tests by just the following directions. For each choice of pivot coordinate put $z_j=R$ and let the other real and imaginary parts range independently from $-R$ to $R$ in integer steps. Keep the trace inequalities. There are at most $d(2R+1)^{2d-2}$ tests per outcome plus the trace test.

For a unit minimum eigenvector $x$, choose a largest-modulus entry $x_j$. Round the nonpivot coordinates of $Rx/x_j$ to the grid. The squared distance of $x$ to the resulting complex line is at most $|x_j|^2(d-1)/(2R^2)\le\gamma$. If the least eigenvalue is $-a<0$ and the largest is $M$, positivity on this line gives $a\le\gamma M/(1-\gamma)$. Since $\operatorname{Tr}E\ge M-(d-1)a$, this implies $a\le\gamma\operatorname{Tr}E/(1-d\gamma)$. In particular the polytope is bounded and $s'E+(1-s')\operatorname{Tr}(E)I/d$ is positive. Its vertices and the associated menu remain rational. With $b=d^2$ the revised menu size satisfies
$$
 J'\le {b(1+d(2R+1)^{2d-2})\choose (b-1)d^2}.
$$
The same LP with this menu gives $(s')^2U'_m\le v_*\le U'_m$ with width at most $1-(s')^2\le 2d\gamma\le2^{-m}$. For fixed $d$ the bound on the number of directions per effect now grows as $O_d(2^{(d-1)m})$, compared with $O_d(2^{2dm})$ for the original full box. This counts positivity tests, not the running time of the LP. The revised one-sided bracket has width at most $2^{-m-1}$.

## The rational numbers in the formula

Use $b=d^2$ labeled outcomes including zeros. At level $m\ge1$ set
$$
 L=8d^2\,2^m,\qquad \beta=2d/L^2,\qquad
 \alpha=\beta/(1-\beta),\qquad s=(1+d\alpha)^{-1}.
$$
In real and imaginary coordinates enumerate the vertices of this rational polytope of Hermitian tuples
$$
 \sum_{a=1}^b E_a=I,\quad \mathrm{Tr}\,E_a\ge0,\qquad
 z^*E_a z\ge0\quad(z\in(\mathbb Z+i\mathbb Z)^d,
 |\Re z_j|,|\Im z_j|\le L).
$$
For each vertex put the following measurement into a list $\mathcal D_m$
$$
 D_a=s E_a+(1-s)\operatorname{Tr}(E_a) I/d .
$$
Write $J$ for the list length. Maximize $u\in[0,1]$ with nonnegative variables $p_{fg}$ summing to one indexed by pairs of functions from $[J]$ to $[b]$. Impose for all $x,y,a,b'$ the equations
$$
 \sum_{f(x)=a,\ g(y)=b'}p_{fg}
 =u\,\operatorname{Tr}((D^x_a)^T D^y_{b'})/d+
 (1-u)\operatorname{Tr}(D^x_a)\operatorname{Tr}(D^y_{b'})/d^2 .
$$
Call the maximum $U_m(d)$. Rational vertex enumeration, including for this last LP, suffices. Let $u_m=\min_{1\le j\le m} U_j$. Our answer is
$$
 \boxed{v_*(d)=u_1-\sum_{m\ge1}(u_m-u_{m+1})},\qquad
 0\le u_m-v_*(d)\le 1-s_m^2\le2^{-m}.
$$
Here $s_m$ is the level-$m$ value. No unknown tests or input-dependent convergence criterion enter the numbers. The endpoint itself is local because each finite scenario is closed and all must hold.

## Justification

Every genuine tuple is in the outer polytope. Round the real and imaginary coordinates of $Lx$ to nearest integers for a unit eigenvector $x$ of the smallest eigenvalue of one effect $E$. The resulting nonzero vector after normalization makes squared sine at most $\beta$ with $x$, since the distance from $x$ to the rounded complex line is at most $\sqrt{2d}/(2L)$. If the smallest eigenvalue is $-a<0$ and the largest $M$, the test on this line gives $a\le\alpha M$. Hence $\mathrm{Tr}(E)\ge (1-(d-1)\alpha)M$.

For the needed sharper estimate, apply the same rounding to **each negative eigendirection**, or use the slack in the rounding radius directly. The actual squared sine is at most $\beta/4$. Thus $a\le \beta M/(4-\beta)$ and
$$
 a\le\frac{\beta}{4-d\beta}\mathrm{Tr}(E)
 \le\alpha\mathrm{Tr}(E)
$$
since $(d-1)\beta\le3$. These estimates bound the matrices because their traces sum to $d$. They also show $D_a\ge0$ and the normalization is preserved. Therefore the menu consists of genuine POVMs and every $s$-depolarized $b$-outcome POVM is a convex mixture of menu members. For a size bound one may take
$$
 J\le \binom{b(1+(2L+1)^{2d})}{(b-1)d^2}.
$$
Indeed eliminate the final effect by the sum constraint. The polytope has relative interior at the uniform tuple after discarding the vacuous zero test.

For more outcomes, an extremal POVM has at most $d^2$ nonzero effects. Otherwise a real dependence among them permits opposite small rescalings preserving positivity and the sum. Finite-dimensional convex decomposition and relabeling finish the reduction for each finite setting. A local model for the whole menu is consequently a local model for all the contracted measurements, with independent local randomization **after** receipt of a setting. No conditioning on outcomes is involved. Depolarizing both measurements at visibility $U_m$ is exactly measuring the original POVMs at visibility $s^2 U_m$, by the displayed probability formula. Conversely testing a subset can only increase the threshold. Hence
$$
 s^2 U_m\le v_*(d)\le U_m.
$$
White noise is local and interpolation covers the lower interval. The error bound follows from $1-s^2\le2d\alpha$ and the stated $L$. This proves the formula and also supplies a finite violating menu when a visibility exceeds the threshold by more than the error bound.

## One-sided refinement

Keep the menu on Alice only. Use one probability vector $p_f$ over $b^J$ Alice strategies. For **every** Bob $b$-outcome POVM $B$ require that there **exist** nonnegative numbers $w_{fc}$ with $\sum_c w_{fc}=p_f$ and
$$
 \sum_{f(x)=a} w_{fc}=P_u(a,c|D^x,B).
$$
This is a first-order real closed field test with rational coefficients, so its maximum $W_m$ is computable algebraic. Compactness gives attainment. For a fixed Bob menu the constraints exactly encode locality by sampling $f$ then using conditional responses. If every finite Bob menu works, the closed feasible subsets of the Alice simplex have the finite intersection property and thus a common point. Conversely such a point works for every finite choice. In fact Helly's theorem in dimension $b^J-1$ gives at most $b^J$ Bob settings witnessing infeasibility. The same contraction argument on Alice alone gives $sW_m\le v_*(d)\le W_m$. Use the stronger cutoff $b^J-J(b-1)$ of [Zambrini Cruzeiro and Gisin, Theorem 1(3)](https://arxiv.org/pdf/2611.37893v1) for these nonsignalling data. Indeed the Alice marginals fix $J(b-1)$ independent expectations on the strategy simplex. Independence follows by varying one setting of a deterministic strategy at a time, using its last output as reference. The feasible sets in the preceding Helly argument therefore live in affine dimension at most $b^J-1-J(b-1)$. This recovers the cited cutoff and implies the looser one above. We claim no new general setting bound. For the isotropic family this combines with the rational charts to give a finite test with an explicit absolute error and a computable algebraic endpoint. With $J'$ chart settings, any physical visibility above $v_*+2^{-m-1}$ has a witness with at most $(b^{J'}-J'(b-1))$ Bob settings since it exceeds the chart value $W'_m$.

## Sources

- [PC-8711](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8711)
- [Hirsch et al., Algorithmic construction of local hidden variable models for entangled quantum states](https://arxiv.org/abs/1512.00262)
- [Improved local models and new Bell inequalities via Frank-Wolfe algorithms](https://arxiv.org/abs/2302.04721)
- [Werner and Isotropic States Separate Quantum Steering from General-Measurement Bell Nonlocality in Every Dimension](https://hexagonmath.org/pdf/2612.01720v1)
