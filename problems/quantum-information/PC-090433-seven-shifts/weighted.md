# A weighted classical obstruction and the common rate and distance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Use the notation and seven-shift inequality (4) of the [main proof](README.md). Here is a stronger consequence for $z=\min(k,d)$ tending to infinity. For all sufficiently large $z$,
$$
                   n>7k+9.424\,z,\qquad
                   \frac{\min(k,d)}n<\frac{125}{2053}.                 \tag{5}
$$
In particular a common asymptotic lower bound on rate and relative distance cannot exceed $125/2053$. We also derive a check-weight-dependent refinement. The numerical constants below are rational choices with strict slack, with no claim of optimality.

## Two types of systematic code

Write $t_S,t_B$ for the final pivot counts in the two quotient procedures for $S,BA$ respectively. Thus
$$
                   n\ge 7k+m+t_S+2t_B.                               \tag{6}
$$
For each row of the following table and every $1\le l\le k$ there is a linear map $L:\mathbf F_2^l\to\mathbf F_2^t$ satisfying
$$
              |Lx|+w|x|\ge d\qquad(x\ne0).                           \tag{7}
$$
The graph code $(Lx,x)$ has a parity-check matrix with both row and column weights at most $wW$ if the original stabilizers admit a presentation of check weight and participation at most $W$.

| Number $t$ of check coordinates | Weight $w$ on each message coordinate |
| --- | --- |
| $m$ or $t_S$ | $1$ |
| $t_B$ | $2$ |

For the first row, take the information set of size $t+k$ used in the corresponding distance argument in the main proof. The restricted flip matrix has rank $t$. Choose $t$ independent columns as pivots, leaving the remaining $k$ positions as systematic bits. Its kernel is the required code. Setting any $k-l$ of the systematic positions to zero and deleting them proves the assertion for $l$. Use the original sparse flip checks restricted to the surviving representatives as parity checks. Choosing independent rows is allowed. No row reduction on the physical checks is needed.

For the second row let $U$ be the final pivot span for $BA$. In every nonzero fiber list all sites in any order. Use the edges of the path in this order as pairs of sites. Their indicators span every even vector there. Include the individual nonpivot sites in the zero fiber as singleton pieces. Each piece has flip syndrome in $U$, hence has a unique correction supported on the $t_B$ pivots. The corrected pieces are in $A^\perp$ and span each address because it has even parity on each nonzero fiber and its pivot part is determined by its nonpivot part. Choose $k$ distinct pieces whose corrected words are independent modulo $C^\perp$, and keep any $l$ of them. Their nonpivot parts are independent as well, since the correction is linear in the nonpivot part. A nonzero combination of the corrected words has weight at least $d$. Its pivot support is exactly $Lx$ for a linear map $L$, and its remaining weight is at most $2|x|$. This proves (7). This step retains the cost per selected bit, which is lost on simply bounding the total support by $t_B+2l$.

For the sparse presentation, use the physical flip checks on the pivot columns and append the syndrome columns of the chosen pieces. In each row a site appears in at most two pieces, or once as a pivot. Each new column is the sum of at most two physical columns. The matrix has rank $t_B$ by the independent pivots and its kernel is the graph code. This proves the sparsity assertion. All statements about column spans are unchanged if a redundant flip list is used in place of a basis, since the map on the column space is injective.

## A spectral test for (7)

This is a two-weight version of the ball argument in the first linear programming bound. See [Navon and Samorodnitsky](https://arxiv.org/abs/math/0702425) and, for the coset-leader refinement, [Iceland and Samorodnitsky](https://arxiv.org/pdf/1402.5051#page=2). We give the argument for this application.

Pass to a sequence with $t/l\to c>0$ and $d/l\to D>0$, both finite, as $l\to\infty$. For $0<p,q<1/2$ write
$$
       F(p)=1-2\sqrt{p(1-p)},\quad
       h(p)=-p\log_2 p-(1-p)\log_2(1-p).
$$
Then
$$
              c F(p)+wF(q)<2D
           \quad\Longrightarrow\quad c h(p)+h(q)\ge 1.               \tag{8}
$$
For a fixed sparse presentation as in the table the right side may be strengthened to
$$
        c h(p)+h(q)\ \ge\
        1-\frac{c}{(wW)^2}\log_2\big(1-\min(p,q)^{wW}\big).           \tag{9}
$$

To prove this let $E$ be the graph code and use the quotient of the $(t+l)$-cube by $E^\perp$. It has $2^l$ vertices. Sum coordinate translations, counting the first $t$ with weight one and the last $l$ with weight $w$. This weighted adjacency has degree $a=t+wl$ including multiplicities and loops. Its characters are indexed by $E$. Their eigenvalues are $a-2(|Lx|+w|x|)$, hence at most $a-2d$ off the constants.

Let $X$ be the product of balls of radii $\lfloor pt\rfloor,\lfloor ql\rfloor$ in the unquotiented cube. Its induced adjacency has a nonnegative principal vector $f$ with eigenvalue
$$
               \rho\ge 2t\sqrt{p(1-p)}+2wl\sqrt{q(1-q)}-o(l).
$$
Indeed on an $N$-cube, the normalized level indicators in the last $\lfloor\sqrt N\rfloor$ levels of a ball of radius $\lfloor uN\rfloor$ have successive adjacency entries $\sqrt{(j+1)(N-j)}$ from level $j$ to $j+1$. The sum of these orthonormal indicators has Rayleigh quotient at least $2N\sqrt{u(1-u)}-o(N)$. Use a tensor product for the two balls. Extend $f$ by zero. The full adjacency satisfies $Af\ge\rho f$ pointwise since all entries are nonnegative.

Push $f$ forward by summing on cosets. Translation commutes with this pushforward, so the quotient vector $g\ne0$ satisfies the same pointwise inequality. Its Rayleigh quotient is at most
$$
        a-2d+2d\frac{\|g\|_1^2}{2^l\|g\|_2^2}
        \ \le\ a-2d+2d\frac{|\pi(X)|}{2^l},
$$
where $\pi$ is the quotient map. The strict condition in (8) gives $\rho-(a-2d)=\Omega(l)$. Thus the quotient image must contain a constant fraction of all vertices. The product ball has size at most $2^{t h(p)+l h(q)}$, giving (8).

For (9), choose $t$ independent check rows and greedily select at least $t/(wW)^2$ with disjoint nonempty supports. Indeed each chosen row eliminates at most $(wW)^2$ rows including itself. In each coset meeting $X$ choose an element of $X$ of minimum Hamming weight. Its support contains none of the selected rows in full, since adding that row would only turn ones to zeros. Under the product Bernoulli distribution with parameters $p,q$ these avoidance conditions are independent and each has probability at most $1-\min(p,q)^{wW}$. Every point of $X$ has probability at least $2^{-t h(p)-l h(q)}$. Counting the chosen representatives by this measure proves (9).

## Constants for a common lower bound

Use $l=z$. The codes in (7) have distance at least $z$ in their weighted metric, so use $z$ in place of $d$ in (8), with $D=1$. The values below satisfy both strict inequalities
$$
         c_0 F(p)+w F(q)<2,\qquad c_0 h(p)+h(q)<1.
$$

| $w$ | $c_0$ | $p$ | $q$ |
| --- | --- | --- | --- |
| 1 | 2.5275 | 0.04931 | 0.04931 |
| 2 | 2.1845 | 0.01065 | 0.25177 |

The decimals are exact. The [rational certificate](check_weighted.py) verifies the inequalities using square-root lower bounds and interval bounds for logarithms. To reproduce them by hand, reduce each positive log argument by powers of two to $y\in[1,2]$. Put $u=(y-1)/(y+1)$. After summing $2u^{2j+1}/(2j+1)$ for $0\le j<16$, the remainder is between zero and $2u^{33}/(33(1-u^2))$. The same bounds at $y=2$ provide $\ln 2$.

If $t\le c_0z$ along a subsequence, pass to a convergent subsequence of $t/z$. The limit is at least two by the logarithmic-dimensional Griesmer estimates in the main proof, applied also to $t_B$ itself. Both strict inequalities persist for the smaller limit, contradicting (8). Consequently $m,t_S>2.5275z$ and $t_B>2.1845z$ for sufficiently large $z$. Substitution in (6) proves (5). The same substitution into the higher-level shift count gives
$$
          n>(2^h-1)k+
             \big[2(2.5275)+(2^{h-1}-2)(2.1845)\big]\min(k,d)
$$
for fixed $h\ge3$ and sufficiently large $\min(k,d)$.

The numerical example uses only (8). Equation (9) gives further restrictions depending on the LDPC constant. Neither test rules out small positive values of both rate and relative distance, which is the unresolved part of [PC-90433](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90433).
