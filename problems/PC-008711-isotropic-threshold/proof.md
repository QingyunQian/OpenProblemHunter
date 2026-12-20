# A rational series for the all-POVM isotropic Bell threshold with a uniform stopping rule

Qingyun Qian and Huai-Ming Yu

Let $v_*(d)$ be the largest visibility in PC-8711. Here is one exact function of $d$, using only integer operations and a uniformly convergent sum. It gives certified digits at a prescribed precision. The size bound is for decidability of separated instances, not numerical efficiency.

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
This is a first-order real closed field test with rational coefficients, so its maximum $W_m$ is computable algebraic. Compactness gives attainment. For a fixed Bob menu the constraints exactly encode locality by sampling $f$ then using conditional responses. If every finite Bob menu works, the closed feasible subsets of the Alice simplex have the finite intersection property and thus a common point. Conversely such a point works for every finite choice. In fact Helly's theorem in dimension $b^J-1$ gives at most $b^J$ Bob settings witnessing infeasibility. The same contraction argument on Alice alone gives $sW_m\le v_*(d)\le W_m$. The proof uses only finite-dimensional convexity. The underlying shrinkage approach is related to Hirsch et al. The explicit grid, normalization, common-game formula and precision rule specify the representation here.

## Sources

- [PC-8711](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8711)
- [Hirsch et al., Algorithmic construction of local hidden variable models for entangled quantum states](https://arxiv.org/abs/1512.00262)
- [Improved local models and new Bell inequalities via Frank-Wolfe algorithms](https://arxiv.org/abs/2302.04721)
- [Werner and Isotropic States Separate Quantum Steering from General-Measurement Bell Nonlocality in Every Dimension](https://hexagonmath.org/pdf/2612.01720v1)
