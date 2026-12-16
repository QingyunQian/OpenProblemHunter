# A degree bound on antipodal pair events along a trace-closed loop

Let $W(z)$ be a fixed eight-dimensional unitary with $k$ designated rows multiplied by $z$, with both groups of diagonal entries separately summing to zero. Write $D=\det W$, $E=e_3(W)$ and $Q=e_5(W)$, all polynomials in $z$. Suppose $E$ has no zeros on the unit circle and let $r$ count its zeros in the open unit disk with multiplicity. Put

$$
S(z)=\prod_{i<j}(\lambda_i+\lambda_j),
$$

where $\lambda_i$ are the eigenvalues of $W(z)$ with multiplicities. If $S$ is not identically zero, its number $b$ of unit-circle zeros counted with multiplicity satisfies

$$
|8r-3k|\le b\le k(8-k).
$$

To see the lower bound, for a complex parameter $w$ form $N_w(z)=\det(EW^2+wQ I)$. On $|z|=1$ we have $Q=D\overline E$ and $|E|=|Q|>0$. Hence $N_w$ has no unit-circle zeros when $|w|\ne1$. Its winding for $|w|<1$ equals that at $w=0$, namely $8r+2k$. For $|w|>1$ it is $8(k-r)$, obtained by scaling $EW^2$ down to zero. Thus $N_1$, if nonzero, has at least $|16r-6k|$ unit-circle zeros with multiplicity. Indeed, choose concentric circles immediately inside and outside the unit circle excluding all other roots of $N_1$ from the intervening annulus. The two root counts inside these fixed circles remain unchanged for $w$ near one, and bracket both winding counts.

Let $p(t)=\det(tI-W)$. Since $e_1=e_7=0$ on $|z|=1$, these polynomial identities hold for all $z$. Consequently

$$
p(-\lambda_i)=2\lambda_i^3(E\lambda_i^2+Q).
$$

Taking the product over all eight eigenvalues in the factored and expanded forms gives $2^8 D S^2=2^8 D^3 N_1$, or $S^2=D^2 N_1$. Thus $N_1$ has twice the unit-circle zero count of $S$.

For the upper bound, $S$ is the determinant of the additive second compound, the operator $u\wedge v\mapsto Wu\wedge v+u\wedge Wv$. Triangularizing $W$ gives the product formula. Of its 28 rows, the $\binom{k}{2}$ indexed by two designated rows are divisible by $z$, the $\binom{8-k}{2}$ indexed by two other rows are constant, and the $k(8-k)$ mixed rows have degree at most one. Removing the first common powers leaves a polynomial of degree at most $k(8-k)$.

In particular a closed three-set with winding three forces all 15 residual roots onto the unit circle. For a closed four-set with winding three the bound is only 12 out of 16. There is no general strict improvement excluding this case. Take $W(z)$ block diagonal consisting of $z$ times a cyclic three-shift and a cyclic five-shift, with an additional $z$ multiplying one row of the five-shift. Its characteristic polynomial is $(t^3-z^3)(t^5-z)$ and $E=z^3$ for $k=4$. Both traces vanish separately at degree one. Cross-block antipodal pairs require $\lambda^3=z^3$ and $\lambda^5=-z$, equivalent to $z^{12}=-1$. Hence there are exactly 12 distinct unit-circle events. This fixed-order example is a monomial matrix, so it places no obstruction on the original question allowing row permutations.
