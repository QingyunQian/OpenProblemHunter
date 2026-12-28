# First crossing and a fixed-parameter elimination test for nonlinear QWZ strips

Both closures in the crossing test are fiberwise with u, t, κ and W fixed. Only the state, momentum and energy may approach the candidate. Eliminating parameters before this closure could include a point approached through different norms.

I use “crossing” for a continuous branch, a graph over edge momentum in a neighbourhood of a zero, with energy taking opposite signs on the two sides. I also give a finite test for continuation over a prescribed arc. Localization at finite width can be specified by a fixed fraction of norm within a prescribed boundary depth. A compact left or right state satisfies this with fraction one at the crossing. A crossing is not a claim about dynamical stability.

## Strip equations and the first threshold

Let $t>0$ multiply the sine and cosine hopping terms, $s=\pm\sin k_y$, $c=\cos k_y$ (choose the sign of $s$ according to the edge convention), $\mu=u/t+c$, and $\sigma=\mathrm{sign}\,\kappa$ for nonzero $\kappa$. Divide the energy by $t$, rescale amplitudes by $\sqrt{|\kappa|/t}$, and put $W=|\kappa|w/t$. In the $\sigma_y$ eigenbasis the sine term along the edge is diagonal. The $x$ hopping $(\sigma_z\mp i\sigma_x)/2$ is a unit transition between those eigenvectors. With a choice of ordering and reflection this gives
$$
 T A=(E+s)B,\quad T^\dagger B=(E-s)A,\qquad
 T_{ii}=\mu+\sigma(|A_i|^2+|B_i|^2),\quad T_{i,i+1}=1,\quad
 \|A\|^2+\|B\|^2=W. \tag{1}
$$
All other entries vanish. The equations imply $|E|\ge|s|$ by squaring the frozen Hermitian block matrix, and
$$
 E(\|A\|^2-\|B\|^2)=sW
$$
by subtraction. In particular a zero requires $c=c_0=\pm1$. Write $\mu_0=u/t+c_0$, $a=-\sigma\mu_0$.

**Threshold theorem.** For every finite width $N\ge1$ at this momentum, if $a\le0$ there is no nonzero zero-energy state. If $a>0$ the least norm giving an actual crossing is exactly $W=a$, attained by a state confined to one boundary column at the crossing. Thus in physical units $\kappa w=-u-tc_0$. Take the least positive candidate over the two momenta to find first onset. The result concerns first onset, not a claim that every larger norm works.

Necessity follows from triangularity. At a zero some diagonal entry must vanish. A nonzero $A$ is supported from the left through the first zero, inclusive, by the recurrence $A_{i+1}=-T_{ii}A_i$. A nonzero $B$ similarly reaches the last zero from the right. Hence some zero diagonal site is occupied and costs exactly $a>0$. At $W=a$, $A=\sqrt a\, e_1,B=0$ is a zero. It remains to show it belongs to a crossing at **fixed** $W$.

## Resolving the opposite zero mode

Use real amplitudes for this construction. At the displayed state $T_0$ has right kernel $e_1$ and unit left kernel $v$, with $v_i=v_1(-1/\mu_0)^{i-1}$, $v_1>0$. Set $z=v_1^2=(\sum_{i=0}^{N-1}a^{-2i})^{-1}$. For $N=1$ the mass at fixed norm is $c-c_0=O(s^2)$ and the explicit energies $\pm\sqrt{s^2+(c-c_0)^2}$ can be joined with slope one and limiting vector $e_1$ in the first block.

For $N>1$ write $c=c_0\sqrt{1-s^2}$, $B=s(bv+Y)$, $Y\perp v$. Obtain positive $A_1$ from the norm and set
$$
 E=s\,{a\over a-2\|B\|^2}.
$$
Solve the first equation of (1) projected onto $v^\perp$ and the second divided by $s$ projected onto $e_1^\perp$. At $s=0$, $A_{\ge2}=0,Y=0$ solve these for every finite $b$. The Jacobian in these variables is block triangular with invertible diagonal blocks $T_0:e_1^\perp\to v^\perp$ and its adjoint. Indeed the first variation of $A_1$ vanishes in those variables at zero. The implicit functions are analytic in $s^2,b$ and $A_{\ge2},Y=O(s^2)$ locally. The omitted projection of the second equation then follows from the norm identity once the first equation holds, since $A_1\ne0$.

Project the first equation on $v$ and divide by $s^2$. Its limiting equation is
$$
 2b=\sqrt{az}\left[-c_0/2-\sigma(1-z)b^2\right].
$$
Here the diagonal shift on column one includes both the lost norm $-s^2 b^2$ and the returned local intensity $s^2 b^2 z$. All changes on other columns multiply vanishing $A_i$. The discriminant is $4-2c_0\sigma az(1-z)>0$. For $a\le1$ use $z(1-z)\le1/4$, and for $a>1$ use $1-z\le a^{-2}$ by the geometric sum. Each simple root continues by the implicit function theorem. Thus $E=s+O(s^3)$ on a fixed-norm crossing. Any fixed localization fraction less than one is retained near it, with a neighbourhood that can depend on width. This proves sufficiency, including arbitrarily large finite widths.

## All zero candidates, including multiple columns

Here and below use the dimensionless intensities. At $c_0$, propagate a left intensity by $F(x)=x(x-a)^2$. A positive left prefix of length $j$ ending at a zero diagonal without overlap has iterates
$$
 x,F(x),\ldots,F^{j-1}(x)=a
$$
strictly positive, with no earlier hit of $a$. Its norm is their sum. The right list is identical in reverse. These one-sided solutions exhaust the pure kernels. For disjoint nonempty supports choose lengths with sum at most $N$, add the two norms, and leave any intervening sites blank. For a common terminal site $j$, propagate the two positive sequences from opposite edges to $j$, avoiding earlier zeros. The two last intensities must **sum** to $a$. Add both full sums to obtain $W$. Phases at the starting ends can be arbitrary. Conversely the triangular recursions verify each prescription exactly. This includes the possibility of continuous sets of norms and avoids rejecting two-sided solutions by a one-sided shooting rule.

### A two-column crossing at every width $N\ge2$

Choose $\sigma=1$, $a=8/3$, so $x=2/3$ has $F(x)=8/3$. The norm is $10/3$, with $A=\sqrt x(1,2,0,\ldots)$ and $B=0$. Here $v_1=0$, $z=v_2^2=1/\sum_{i=0}^{N-2}a^{-2i}$. Use the same projection construction as above with $E=sW/(W-2\|B\|^2)$ and the second projection perpendicular to this new $A(0)$. For clarity, the first projected equation on the tangent to the norm sphere has invertible derivative. In the homogeneous linearization the tail $A_3,\ldots,A_N$ has image supported in rows $2,\ldots,N$ perpendicular to $v$, and maps bijectively onto that space. Row one determines the remaining tangent direction, since in the variable $\delta|A_1|^2$ its coefficient after multiplication by $4\sqrt x$ is $4x-5=-7/3$. The second projected derivative in $Y$ is again the restricted adjoint of the frozen $T_0$.

Writing $|A_1|^2=x+s^2 X+O(s^4)$, the row-one equation yields
$$
 (4x-5)X=b^2+2c_0x .
$$
The second-site diagonal shift divided by $s^2$ tends to $-c_0/2-X-(1-z)b^2$. The remaining projection thus reads
$$
 2b=\sqrt{8z/3}\,[c_0/14+(z-4/7)b^2].
$$
It has a simple real root for every $0<z\le1$ by the discriminant (or the linear equation). The omitted equation again follows by taking inner products, since $A(0)^TA(s)$ stays nonzero. Hence this is an actual family of two-column crossings at fixed norm, including arbitrarily wide strips.

## Deciding the remaining crossings

There is also a terminating criterion for every finite width, including singular roots. It is more expensive than shooting. For algebraic data use real closed field elimination as follows.

1. Take the zero candidates above, or equivalently the zeros of (1). Fix the target boundary, depth $d_0$ and fraction $0<f<1$ if desired. Impose $\sum_{i\le d_0}(|A_i|^2+|B_i|^2)\ge fW$ on the left, for example.
2. Split all variables into real and imaginary parts, use $c^2+s^2=1$, $cc_0>0$. Make the two semialgebraic sets (1) with $s>0$ and $s<0$ respectively and $Es>0$ in both. Keep u, t, κ and W fixed throughout both closures, varying only state, momentum and energy. Intersect these fiberwise closures with the **same** candidate at zero. Repeat with $Es<0$. Keep the union. Closure membership is a polynomial quantifier test: for every positive radius there exists a point of the set at squared distance smaller than its square. Project out the zero state for a parameter-only answer.
3. Necessity follows by taking both limits. Sufficiency follows by semialgebraic curve selection on each side and one-variable monotonicity on shortening the arcs. The nonzero sine coordinate then parametrizes each arc, and the two limits agree. Global phase is harmless since the equations include all representatives. Thus the test distinguishes touches, spurious determinant zeros and actual crossings. With parameters free it gives a finite decomposition into intervals, points or semialgebraic regions. It need not be fast.

For following a graph over a longer closed momentum interval one can subdivide into monotone charts on the circle, adding any desired polynomial energy-window conditions. Use semialgebraic triviality of the projection onto the chart coordinate over finitely many open subintervals. Label edges by connected components of the trivialized fibres. At a cut require a common allowed limit point of the adjacent component families, with endpoints treated one-sidedly. This criterion is exact: join short curve-selection sections near the cuts by a path in the intervening connected semialgebraic fibre in the trivialization. This handles continuation with prescribed endpoint windows as well as local crossing. The real-algebraic tools used here are the standard curve selection, monotonicity, Hardt triviality and quantifier elimination theorems.

## Bulk comparison and spacing

For a uniform bulk intensity $w_b$, a band closing requires both sines zero and $(u+\kappa w_b)/t\in\{-2,0,2\}$, by the Bloch vector. For the specified edge momentum this is $|\mu_0+\kappa w_b/t|=1$. The compact onset instead has a zero **local** mass. For instance $0<a<1$ puts the first positive same-momentum bulk boundary at $|\kappa|w_b/t=a+1$, after the compact crossing under equal numerical intensity parameters. For $a>1$ the first same-momentum boundary is $a-1$, before the crossing. Other momenta are checked by the same two tests. The strip total need not equal the bulk intensity per site. Equal total norm spread uniformly across $N$ columns would give $w_b=w/N$.

For (S48) of [the QWZ supplement](https://arxiv.org/pdf/2307.16827) insert $t=1/h$ and the on-site mass in that equation, including any chosen Wilson offset in $u(h)$. The first compact norm is $-(u(h)+c_0/h)/\kappa$ when positive. Every fixed-length terminal recursion uses $a=-\sigma(hu(h)+c_0)$ and converts its norm back by $1/(h|\kappa|)$. If $u$ is bounded and $\kappa$ fixed, the threshold diverges as the spacing vanishes, so fixed finite total norm cannot support these exact finite-strip zeros at sufficiently small spacing. A canceling mass offset changes this conclusion and is covered by the displayed formula. At fixed hopping the two constructions persist in every finite width. This statement does not interchange an infinite-width limit with the limit of vanishing energy, or identify exponentially small edge splitting with an exact zero. In the linear limit $\kappa=0$ the frozen strip has a zero iff $\mu_0=0$; the decoupled boundary kernel at that momentum produces the linear crossing by diagonalizing the frozen block via singular values (the smallest singular value is $O(s^2)$ by a boundary trial vector).
