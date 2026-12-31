# PC-1581 · A quantitative exponent loss for Hénon saddles in different homoclinic classes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Vanishing hyperbolicity of infinite families of pairwise homoclinically unrelated Hénon saddles](https://openrsi.foundation/openrsi-physics/commons/p/PC-001581/)

**Partial result**

Along any weakly convergent sequence of saddle orbit measures in different homoclinic classes, the limsup of the weaker hyperbolicity is at most three quarters of the averaged positive exponent of the limit in the volume-nonincreasing time direction. The factor improves explicitly for nonunit Jacobian.

This does not preclude an upward jump of the averaged exponent at a limiting measure and therefore does not settle the unrestricted conjecture.

## A quantitative loss of hyperbolicity is necessary

Write $F=f_{c,b}$ if $|b|\le1$ and $F=f_{c,b}^{-1}$ otherwise. Reversal exchanges stable and unstable curves and preserves the question, including the common phase shift since the points are periodic. Put $\delta=|\log|b||$, so $|\det DF|=e^{-\delta}$. All periodic orbits lie in one compact square $K$. Indeed at the largest absolute coordinate $M$ of a periodic sequence, the recurrence gives $M^2\le(1+|b|)M+|c|$.

Take any $L>0$ with $\sup_K\log\|DF\|\le L$ and put
$$
 C=\frac{L}{L+\delta},\qquad \gamma=1-\frac1{2(1+C)}\le\frac34 .
$$
For an invariant probability $\mu$ supported on the bounded orbit set define
$$
 H(\mu)=\lim_{N\to\infty}\int N^{-1}\log^+\|DF^N(x)\|\,d\mu(x)
       =\int \max(\chi_1(F,x),0)\,d\mu(x),
$$
where $\chi_1$ is the top Lyapunov exponent. The equality follows by the multiplicative ergodic theorem and bounded convergence. The limit also equals the infimum by subadditivity.

**Theorem.** Suppose saddle orbits in pairwise different homoclinic classes have uniform orbit measures converging weakly to $\mu$. Then
$$
 \limsup_j\min(|\lambda^-(p_j)|,|\lambda^+(p_j)|)\ \le\ \gamma H(\mu).
 \tag{1}
$$
No entropy, mild dissipativity or domination hypothesis is imposed. In particular, whenever the averaged positive exponent is continuous at the limit along this sequence, it must vanish there. A counterexample to the question would require a definite upward jump at some measure limit, at least a factor $4/3$ relative to the positive subsequential exponent. This leaves open whether such jumps can sustain distinct classes.

### A uniform curve estimate

We first give a local construction for a $C^2$ surface diffeomorphism $G$ on the plane along an orbit $x_i=G^i x_0$ in a fixed compact set. Let $s$ be a unit vector, $A_n=\|DG^n(x_0)s\|$. Suppose there are uniformly bounded $h_i\ge0$ and fixed constants $K_0,\kappa>0$ with
$$
 \|(DG^{m-n}(x_n))^{-1}\|\le K_0\exp\Big(\sum_{i=n}^{m-1}h_i\Big)
 \quad(0\le n\le m),
 \qquad
 A_n^2\exp\Big(\sum_{i=0}^{n-1}h_i\Big)\le K_0 e^{-\kappa n}.
 \tag{2}
$$
There is a curve at $x_0$, tangent to $s$, of uniform size with uniformly Lipschitz first derivative, all of whose points approach the specified forward orbit. For a periodic saddle with $s$ stable it lies in the stable manifold.

Indeed put $D_i=DG(x_i)$, $R_i(z)=G(x_i+z)-x_{i+1}-D_i z$. On a fixed small ball the remainders have uniform quadratic and derivative bounds. On the Banach space with norm $\sup_n|z_n|/A_n$ consider
$$
 (\mathcal T_t z)_n=t\,DG^n(x_0)s
  -\sum_{m=n}^\infty (D_m\cdots D_n)^{-1}R_m(z_m).
$$
With $B_n=\exp(\sum_{i<n}h_i)$ over $i\ge0$, the normalized sum of coefficient bounds is
$$
 \sum_{m\ge n}\frac{\|(D_m\cdots D_n)^{-1}\|A_m^2}{A_n}
 \le\frac{K_0 e^{\sup h_i}}{A_nB_n}\sum_{m\ge n} B_m A_m^2
 \le K_1 e^{-\kappa n},
$$
because $1/A_n\le K_0 B_n$. Therefore on a sufficiently small fixed ball the map is a contraction of Lipschitz constant at most $1/2$ into itself for $|t|$ small. Differentiation in $z$ has uniformly Lipschitz derivative there by the same bound and the uniform Hessian estimate. Thus the fixed point depends $C^{1,1}$ on $t$ with uniform bounds, by inverting $I-D_z\mathcal T_t$ via its Neumann series. Its derivative at zero is $(DG^n(x_0)s)_n$. Canceling successive sums gives $z_{n+1}=D_n z_n+R_n(z_n)$. Since $A_n\to0$, the curve $x_0+z_0(t)$ has the asserted properties. The construction also applies to $F^{-1}$.

### Directional estimates along a periodic orbit

Suppose (1) fails. Pass to a subsequence with positive limiting weak exponent $\ell>\gamma H(\mu)$. On each saddle the weak exponent is the unstable exponent $\lambda$ of $F$, since its other exponent is $-\delta-\lambda$. Write $x_i=F^i x_0$ on such an orbit with unit stable and unstable vectors $S_i,U_i$. Fix a large integer $N$ and put
$$
 h_i=N^{-1}\log^+\|DF^N(x_i)\|,\quad
 s_i=-N^{-1}\log\|DF^N(x_i)S_i\|,\quad
 u_i=N^{-1}\log\|DF^N(x_i)U_i\|.
$$
All sequences use all successive indices, not a subsampled orbit. In dimension two the inverse norm of a matrix equals its norm divided by its absolute determinant. Thus
$$
 0\le h_i\le L,\quad
 d_i^s=h_i+\delta-s_i\ge0,\qquad d_i^u=h_i-u_i\ge0.
$$
With bars denoting period averages, both deficits have the same average $\bar h-\lambda$. This follows by multiplying on the invariant lines and counting the $N$ occurrences of each one-step factor.

For a small $\kappa>0$ call an index $i$ forward good if every finite nonempty sum starting there of
$$
 g_j^s=2s_j-h_j-\delta-\kappa=h_j+\delta-2d_j^s-\kappa
$$
is nonnegative. Call it backward good if every such sum ending at $i-1$ of
$$
 g_j^u=2u_j-h_j-\kappa=h_j-2d_j^u-\kappa
$$
is nonnegative. Since $\ell>\gamma H(\mu)$ we may choose $\kappa$ small, then $N$ arbitrarily large and fixed, so that for every sufficiently late orbit
$$
 \bar h-(1+C)(2(\bar h-\lambda)+\kappa)>0
 \tag{3}
$$
with a uniform margin. Indeed $\bar h$ tends at fixed $N$ to the corresponding integral by weak convergence, and those integrals tend to $H(\mu)$. Both $g$ sequences then have positive mean.

For a positive-mean periodic sequence, the sum over starts of negative partial sums is nonpositive. To see this let $r_i$ be the minimum of all partial sums starting at $i$ including the empty sum. It is periodic and nonpositive. At a bad start $g_i=r_i-r_{i+1}$, whereas at a good start $r_i-r_{i+1}\ge0$. Sum over a period. The reversed statement holds for ends. Writing $\overline{\mathbf1_B h}$ for the mass of an index set in the $h$ weights divided by period, this gives
$$
 \overline{\mathbf1_{\rm forward\ bad} h}
 \le C (2(\bar h-\lambda)+\kappa),\qquad
 \overline{\mathbf1_{\rm backward\ bad}(i) h_{i-1}}
 \le 2(\bar h-\lambda)+\kappa .
$$
Here $h\le C(h+\delta)$ for $0\le h\le L$. Shifting the second weight from $h_{i-1}$ to $h_i$ costs $O(1/N)$ since one canceled derivative block leaves two endpoint factors with bounded norms and inverses. Likewise $|u_i-u_{i-1}|=O(1/N)$ by invariance of the unstable line. Choose $N$ large enough for the error in (3) and also for $2u_i-h_i\ge\kappa/2$ at backward good indices. Hence every late orbit has an index good in both directions. Take it as index zero.

At this index $\|DF^N S_0\|\le e^{-N\kappa/2}$ whereas $\|DF^N U_0\|\ge e^{N\kappa/4}$. The norms of $DF^N$ are bounded for fixed $N$ along all these orbits, giving uniform separation of the two unoriented lines.

### Recovering (2) and transverse intersections

For any segment $[a,b)$ of indices, with constants depending on fixed $N$ but independent of segment and orbit,
$$
 \log\|DF^{b-a}(x_a)\|\le \sum_{i=a}^{b-1}h_i+O_N(1).
 \tag{4}
$$
Split into full $N$-blocks in each of the $N$ possible starting residues, bounding the two leftover fragments by $2NL$. Average the bounds. Since the $h_i$ are nonnegative the incomplete set of block starts costs nothing. The inverse bound uses $h_i+\delta$ by the determinant. On each invariant line the log of the forward expansion on the segment equals the sum of $-s_i$ or $u_i$ up to $O_N(1)$ by overlapping the one-step logs, whose absolute values are bounded. These arguments include segments shorter than $N$ by enlarging the constant.

Apply (2) with $G=F$, weights $h_i+\delta$ and direction $S_0$. Its first bound follows from (4), and its second follows by summing $g_i^s$ from zero. For $G=F^{-1}$ use weights $h_{-1-i}$ and direction $U_0$. The inverse norm bound is now (4) itself and the second bound follows by summing $g_i^u$ up to index $-1$. Thus there are stable and unstable arcs of uniform size and regularity at the chosen phase of each orbit.

By compactness extract a subsequence on which the centers and both tangent lines converge. The limiting lines are transverse. In coordinates along them, after shrinking uniformly, stable and unstable arcs are graphs in the two complementary directions with slopes less than $1/3$ over fixed intervals. Their centers are arbitrarily close, so the stable arc of either of two late members crosses the unstable arc of the other transversely, by contraction of the graph composition on a smaller interval. The two crossings use exactly the same chosen phases. Applying the inverse of the first phase shift and reducing the remaining shift modulo the second period gives the common nonnegative shift of the question. This contradicts pairwise unrelatedness and proves (1).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001581/)

[PC-001581](https://openrsi.foundation/openrsi-physics/commons/p/PC-001581/) · [Hénon maps, a list of open problems](https://www.math.univ-toulouse.fr/~buff/Preprints/Henon/Henon.pdf) · [Crovisier and Pujals, Strongly dissipative surface diffeomorphisms](https://arxiv.org/abs/1608.05999) · [Buzzi, Chaos on Surfaces and Beyond](https://doi.org/10.1137/25M1807071)
