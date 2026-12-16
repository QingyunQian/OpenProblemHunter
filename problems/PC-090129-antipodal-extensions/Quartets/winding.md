# A simultaneous quartet test for PC-90129

Fix a row order $V=PU$ and put $a_i=|V_{ii}|$, $L=\sum_i a_i$. For a four-element set $A$, define
$$
\mathcal C_A=\left\{z\in(S^1)^A:\sum_{i\in A}V_{ii}z_i=0\right\},\qquad
F_A(z)=\sum_{\substack{J\subset A\\ |J|=3}}\det V[J,J]\prod_{j\in J}z_j.
$$

**Criterion.** Assume the sum of the three largest $a_i$ is strictly below $L/2$. Suppose that for each three-set $S$ one can exhibit a four-set $A\supset S$ and shapes $x\in\mathcal C_A$, $y\in\mathcal C_{A^c}$ with
$$
|F_A(x)|\le |F_{A^c}(y)|.
$$
Then there is a diagonal phase matrix $D$ for which $DV$ has antipodal spectrum. Different three-sets may use unrelated cuts or shapes. Equality is allowed. One needs no path joining the chosen shapes and no mixed cubic coefficients.

Equivalently, for any four-set $A$ let $I_A$ be the closed interval from the minimum to maximum of $|F_A|$ over $\mathcal C_A$. Failure of solvability in this ordering would force some three-set $S$ such that for *every* four-set $A\supset S$ the entire interval $I_A$ lies strictly above $I_{A^c}$.

## Proof

The length condition makes every quartet strictly closable. Indeed if its longest side were at least the sum of the other three, adjoining the two largest complementary lengths to the longest side would produce a triple at least as long as its complement. Existence of closed shapes follows by splitting into two pairs and choosing the same resultant length in the two triangle intervals, with opposite directions. This also works with one side of length zero. At least seven lengths are positive since with six or fewer the three largest account for at least half.

Write $T=(S^1)^8$,
$$
f(z)=\left|\sum_i V_{ii}z_i\right|^2,\qquad
G(z)=e_3(\operatorname{diag}(z)V)
=\sum_{|J|=3}\det V[J,J]\prod_{j\in J}z_j .
$$
Assume no common zero. By compactness $G$ never vanishes on $T_\epsilon=\{f\le\epsilon\}$ for sufficiently small positive $\epsilon$. We show the inclusion $T_\epsilon\to T$ induces an isomorphism on integral first homology. Using a small positive level avoids any smoothness assumption on the trace-zero locus.

Absorb the phases of the diagonal entries by constant rotations of the coordinate circles. Remove the inactive circles with $a_i=0$ and fix one active phase to one, factoring out the common rotation of the active circles. This is a global torus product decomposition in which $f$ depends only on the remaining active relative phases. On this quotient the positive critical points are isolated. Indeed if the resultant is nonzero, stationarity forces every active link parallel or antiparallel to it. The omitted angular derivative vanishes too, by common rotation invariance.

At such a collinear configuration orient the real axis along the resultant. Write $b_i=\pm a_i$ for the resulting signed active lengths and $R=\sum b_i>0$. In angular perturbations $h_i$ the quadratic term of $f$ is
$$
Q(h)=\left(\sum b_i h_i\right)^2-R\sum b_i h_i^2 .
$$
Its radical is exactly the constant vector direction. A slice transverse to that direction is $\sum b_i h_i=0$. On this slice $\sum b_i h_i^2$ has one fewer positive direction than on the full space, since the removed constant vector is orthogonal for that form and has positive value $R$. Thus the quotient critical point is nondegenerate of Morse index $\#\{i:b_i>0\}-1$. There are at least four positive signs by the strict length hypothesis. Every positive critical point has index at least three.

Choose $\epsilon$ below the least positive critical value. By the [Morse attachment theorem](https://luis.impa.br/aulas/topdif/Milnor_MorseTheory.pdf#page=23) (Milnor, *Morse Theory*, §3, Theorems 3.1 and 3.2), one passes from this sublevel to the entire quotient torus by attaching handles of index at least three. Coincident critical values may be separated by arbitrarily small smooth bumps constant near each critical point, supported in disjoint neighborhoods above $\epsilon$. The gradient is bounded away from zero on the compact transition annuli, so this creates no further critical points. The inclusions across the handles preserve components and integral first homology, by the relative homology sequence. Restoring the factored circles gives the desired isomorphism and connectedness. A related use of the endpoint distance function in planar polygon spaces appears in [Farber and Schütz](https://arxiv.org/abs/math/0609140).

Therefore the winding of $G$ on any loop in $T_\epsilon$ equals $\sum_i m_i w_i$ for a fixed vector $m\in\mathbb Z^8$, where $w_i$ is the coordinate winding. Rotating all coordinates of one trace-zero configuration once gives $\sum_i m_i=3$ by homogeneity. For any four-set $A$ choose any $x,y$ as above and rotate $x$ by a common $t\in S^1$ with $y$ fixed. The trace remains zero. As in [Ma's two-group cubic](https://github.com/giugame/qmiep-unitaries/blob/fcc740455176377b66c8f41c4eb807994668d25a/paper/main.tex), the restriction has the form
$$
p(t)=F_{A^c}(y)+c_1t+c_2t^2+F_A(x)t^3 .
$$
The key is that the *same* vector $m$ governs all cuts and all components. The argument principle gives $0\le\sum_{i\in A}m_i\le3$, counting roots of $p$ in the open disk with multiplicity.

All $m_i$ must be nonnegative. In increasing order, if $m_1<0$, the four smallest having nonnegative sum would imply $m_4\ge1$. Then the four largest would have sum at least four, a contradiction. Since the total is three, take a three-set $S$ containing the support of $m$. Every $A\supset S$ then has winding three. Consequently $p$ has degree three and all roots in the open disk. The root product gives $|F_{A^c}(y)|<|F_A(x)|$ for every such choice, contradicting the criterion.

Hence $G$ and the trace vanish simultaneously. Unitarity gives $e_{8-j}=\det(DV)\overline{e_j}$, so the characteristic polynomial is even. A common phase fixes the first entry of $D$ to one.

## Seven cuts suffice

Identify the eight indices with the vectors of $\mathbb F_2^3$. For each nonzero $u$ take the two affine planes $u\cdot i=0$ and $u\cdot i=1$. Three distinct points $i,j,k$ have two independent differences $j-i,k-i$, so there is a unique nonzero $u$ orthogonal to both. Thus each three-set is covered exactly once among the fourteen planes. It suffices to certify overlapping intervals for each of the seven complementary plane pairs. The extrema of the two intervals witness both required inequalities. This observation still works if the values attained by a quartet have gaps.

For example, for orderings with equal nonzero diagonal moduli one can dephase to a constant diagonal and pair the four phases as $(x,-x,y,-y)$. Writing $c_i=\det V[A\setminus\{i\},A\setminus\{i\}]$ after this dephasing, $|F_A|$ then runs from $\big||c_1-c_2|-|c_3-c_4|\big|$ to $|c_1-c_2|+|c_3-c_4|$ in the pairing order. This follows by factoring out the product of the four phases. The three pairings supply a simple interval test in the flat case.

## A certified dense example with unequal lengths

Let $K$ be the real skew-symmetric integer matrix specified in [quartet.py](quartet.py) and put $V_0=(14I+K)^{-1}(14I-K)$. The program uses exact Gauss–Jordan elimination and checks orthogonality. **Every complex unitary $V$ with $\|V-V_0\|_{\mathrm{op}}\le1/1000$ passes the seven-cut criterion in its original order.** The center has 64 distinct nonzero entry magnitudes, ruling out a two-sided monomial image of a symmetric matrix. Every four-by-four cut energy $2\sum_{i\in R,j\in A}|(V_0)_{ij}|^2$ exceeds one and the largest modulus exceeds $1/2$. In particular the center lies outside both the small-cut-energy test and the monomial Walsh ball of [Ma](https://github.com/giugame/qmiep-unitaries/blob/fcc740455176377b66c8f41c4eb807994668d25a/paper/main.tex). These comparisons address those specific sufficient tests only.

Here is the certificate calculation. Use $D=1/1000$ for the radius in this paragraph, $v_i=(V_0)_{ii}$, $a_i=|v_i|$ and $c_i$ the principal three-minor omitting $i$ from a given quartet at the center. Every diagonal entry changes by at most $D$. The original difference between any five lengths and their complementary three exceeds $8D$, so the strict length hypothesis persists. Each $a_i>D$.

For each pairing $(i,j),(k,l)$ choose a common resultant length $r$ strictly between
$$
r_-=\max(|a_i-a_j|,|a_k-a_l|)+2D,\qquad
r_+=\min(a_i+a_j,a_k+a_l)-2D.
$$
The program skips empty intervals and tests the nineteen interior twentieths of each nonempty interval. For the first pair choose the summands $w_i=v_i z_i=x+\mathrm i y$, $w_j=v_j z_j=r-x-\mathrm i y$, where
$$
x=\frac{r^2+a_i^2-a_j^2}{2r},\qquad y=\sqrt{a_i^2-x^2}.
$$
Use the same construction for the second pair, with either sign for the height, then negate both its summands. The pair resultants cancel. Repeat these choices at the perturbed entries, using the same $r$ and signs. Both triangles exist throughout the ball by the strict margins above, including for complex perturbed diagonals.

Changes in $x,y$ are bounded by
$$
d_x=\frac{D(a_i+a_j+D)}r,\qquad
d_y=\frac{D(2a_i+D)+d_x(2|x|+d_x)}{y}.
$$
Indeed the first estimate uses differences of squared lengths. The second follows by dividing the difference of squared heights by the sum of heights, which is at least $y$. Thus each phase in this pair changes by at most $(D+d_x+d_y)/a_p$ for $p=i,j$, since $v_p(z'_p-z_p)=(w'_p-w_p)-(v'_p-v_p)z'_p$.

After extracting the product of phases, $|F_A|=|\sum_{i\in A} c_i\overline{z_i}|$. Each three-minor changes by at most $3D$ by telescoping its three columns and applying Hadamard's bound, as every column restriction has Euclidean norm at most one. It follows that a bound on the change in $|F_A|$ is $12D$ plus the sum over the two pairs of
$$
(D+d_x+d_y)\left(\frac{|c_i|}{a_i}+\frac{|c_j|}{a_j}\right).
$$

All square roots of nonnegative rationals are bounded by taking an integer square root at scale $2^{72}$ and adding one unit in the last place for an upper bound. The program uses the lower height bound in $d_y$ and in the center calculation. The latter incurs a further error of at most $2^{-72}|c_i/v_i-c_j/v_j|$ per pair. The two signs of the relative height are evaluated separately. For each plane the minimum upper bound over samples bounds the actual minimum from above, and the maximum lower bound bounds the actual maximum from below. The two directional differences per cut, rounded down in millionths, are all positive in [the recorded run](quartet.txt). Hence the claimed inequalities hold uniformly.

Run with Python 3.10 or later, using only the standard library and keeping assertions enabled.

```sh
python3 -IS quartet.py | cmp - quartet.txt
```

The general test is sufficient. This calculation does not establish that every unitary admits an ordering that passes it.
