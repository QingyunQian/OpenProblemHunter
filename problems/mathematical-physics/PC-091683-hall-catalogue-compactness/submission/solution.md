# PC-91683 · An exact scalar limit for the Hall infimum and a compactness test for its attainment

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Which weak-field Hall responses can an isotropic composite attain at fixed phase fraction, contrast and conductivity?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091683/)

**Partial result**

The infimum is a nested limit of finite catalogue minima using just voxel and trigonometric integrals. Exact prescribed fraction and conductivity are recovered by a cubic construction. Attainment is equivalent to survival of the root of a scalar test tree under leaf pruning. I also bound the lower-bound defect above and below by the squared single-pole residual on exact cells.

The criterion is mathematical and infinitary. There is no finite stopping rule, closed-form boundary or classification of the unknown region by elementary inequalities. I mark this as partial given that distinction.

## Scalar formula

Use the normalization in the problem, with $s$ strictly between the two conductivity edges. The following catalogue is universal, independent of the three requested scalars. Level $N$ includes all the following data up to that level, keeping earlier entries.

* A binary mask $X$ on cubes of side $2^{-k}$ on the unit torus, $0\le k\le N$.
* Real trigonometric polynomial matrices $P,Q$ with frequencies of max norm at most $N$, sine and cosine coefficients rational of numerator magnitude and positive denominator at most $N$ (including constants). Require the constant of $P$ to be $I$. At frequency $m\ne0$ require each column of each coefficient of $P$ parallel to $m$, and of $Q$ orthogonal to $m$.

For each entry compute the following scalars using only integrations of finite sums over boxes, with Frobenius norms and normalized measure:
$$
d=|\langle X\rangle-f|+
\|(1+tX)P-Q\|_2+\|\langle Q\rangle-sI\|,\qquad
H=\langle X\operatorname{cof}(P)^{\mathsf T}\rangle,\quad h_c=\operatorname{tr}H/3 .
$$
The answer for the value, with empty minimum $+\infty$, is
$$
\boxed{\displaystyle
b=\lim_{j\to\infty}\lim_{N\to\infty}
\min_{\text{level }N,\ d<1/j} h_c,\qquad \ell=b.}
$$
Each inner sequence decreases, the outer sequence increases. There is **no** isotropy filter on $H$ here. For attainment such a filter is necessary. A separate test is below. At the edges the given bounds already agree.

## Why the catalogue is consistent

For any indicator let $E,J$ be its actual fields. They exist by coercivity and $\|E\|_2\le\sqrt{3r}$ by the constant trial. Orthogonality of $Q-J$ to $P-E$ gives $\|P-E\|_2\le d$. Thus the ordinary response differs from $sI$ by at most $(r+2)d$ and the Hall error is $O_r((1+d)d)$ by the quadratic minor identity and Cauchy–Schwarz.

If a mask is changed on $W$, testing the difference equation by the potential difference gives
$$
\|\widetilde E-E\|_2\le t\|1_W E\|_2 .
$$
Both responses therefore vary continuously in measure at each fixed mask, the Hall estimate using also $\int_W|E|^2$. Approximate any physical cell by dyadic majority masks, then approximate its fields by Fourier truncation and rational coefficients inside the rational linear constraints. This proves $b\le\ell$. It also gives all approximation statements needed later for attaining cells.

For the reverse inequality take catalogue entries with $d\to0$ and $h_c\to b$. They exist since exact cells at interior data exist, also shown by the construction below. First correct fraction exactly. Within the phase that must shrink choose a set of measure $|\langle X\rangle-f|$ with lowest $|E|^2$, splitting a level set as needed. Its field energy is bounded by its relative fraction of the phase times $3r$. As $0<f<1$ this costs $o(1)$ in both responses. Thus we have exact-fraction cells with ordinary tensor $sI+o(1)$ and Hall trace divided by three tending to $b$.

## Cubic replication and exact conductivity repair

Here are details since closure at nearby data alone would not suffice.

First make cubic cells. Take the signed permutation group acting on a centered cube and partition into its congruent fundamental chambers by coordinate signs and ordering absolute values. Fill each chamber with a fine periodic copy of the corrected cell rotated or reflected accordingly, with periods $1/M$. Use the same pattern on the entire first chamber and reflect it. Internal seams are null. For finite $M$ this gives cubic symmetry, hence both tensors are scalar (cofactors under simultaneous orthogonal conjugation transform by the same conjugation). The mean fraction tends to $f$.

To check the field error, inside each chamber take the rotated zero-mean potential scaled by $1/M$ and cut off near chamber faces. Use for the current the same construction with a periodic antisymmetric potential for each zero-mean solenoidal column and add the **common** constant $sI$. Such potentials in $H^1$ follow at each nonzero frequency by inverting the divergence on transverse vectors, with multiplier bounded by a constant over frequency. Divergence of the antisymmetric potential stays solenoidal after cutoff. For fixed original cell and boundary layer width $w$, derivative-of-cutoff terms have norm $O(1/(Mw))$. Squared norms of the replicated fields integrated on the layer tend to their cell averages times layer volume by periodic averaging of $L^1$ functions. Sending $M$ large and then $w$ small gives a compatible field and divergence-free current with residual at most the original mean tensor mismatch plus arbitrarily small error. The preceding coercivity estimate applies also to these nonpolynomial trials. Hence the Hall trace is inherited up to $o(1)$. Repair the remaining small fraction error on invariant low-energy sets. This is possible since the norm of the unique field is invariant, and ties can be split on a fundamental chamber and copied. We now have exact-fraction cubic cells with scalar conductivities $s_i\to s$ and Hall scalars $h_i\to b$.

For comparison cells at $s_-<s<s_+$ use coated balls. For completeness, a core of conductivity $a$ and volume fraction $q$ inside a coating $c$ transmits a linear exterior field with neutral exterior conductivity
$$
s_0=c\frac{a+2c+2q(a-c)}{a+2c-q(a-c)}.
$$
Indeed use potentials proportional to $x_j$ in the core and $x_j(A+B/|x|^3)$ in the shell of unit outer radius. Matching potential and flux at $q^{1/3}$ gives $B/A=-q(a-c)/(a+2c)$, and $A+B=1$ gives the stated exterior flux $c(A-2B)$. Fill a chamber up to null measure by disjoint interior balls using a Vitali covering and copy by symmetry. The scaled correctors vanish at ball boundaries and their squared gradient norms sum proportionally to total volume. The currents minus the exterior constant have zero normal flux on each boundary, so they extend solenoidally and have zero mean by testing against linear coordinates. This gives exact cubic comparisons with $(a,c,q)=(r,1,f)$ and $(1,r,1-f)$, the two edges in the question.

If $s_i\ne s$, choose a cubic-invariant polyhedral region of volume $\alpha_i\to0$ with $|s_i-s|=o(\alpha_i)$, for instance a central cube with $\alpha_i=\sqrt{|s_i-s|}$. At the first endpoint repeat cell $i$ periodically on a sufficiently fine cubical grid. At the second endpoint replace the complete tiles inside that region by copies of the comparison cell on the **other** side of $s$. The region can be taken grid-aligned by rounding its side length symmetrically. The ordinary conductivity of the replacement satisfies
$$
s_{\rm new}\le (1-\alpha_i)s_i+\alpha_i s_-+o(\alpha_i)
$$
for downward repair, by the unit-field trial with cutoffs as above. For upward repair use unit-mean flux trials (divide the phase-cell currents by their scalar effective conductivities) to obtain
$$
1/s_{\rm new}\le (1-\alpha_i)/s_i+\alpha_i/s_++o(\alpha_i).
$$
The latter variational bound follows by completing the square against the exact unit-mean current in the $1/\sigma$ norm. Cutoff errors can be made as small as desired at fixed $i$ before proceeding to the next index. Thus the endpoints straddle $s$. This bracketing also gives initial existence at any interior $s$ by simply interpolating between the two comparison cells.

Interpolate in measure between the endpoints by exchanging equal amounts from the two set differences, in nested order on the fundamental chamber and copying. This preserves exact fraction and symmetry. Continuity gives an exact $s$. All intermediate changes lie inside the replaced region, where the first endpoint field has energy at most $3r$ times the region volume by periodic replication of whole tiles. Hence the Hall change is $O_r(\sqrt{\alpha_i})$ throughout. This proves $\ell\le b$ without invoking a relaxation theorem.

## Attainment using scalar tests only

The following countable tree distinguishes compactness from arbitrarily fine oscillation. Its nodes contain only resolution budgets. Let $D_k X$ be the dyadic cube averages at level $k$ and precompute $T_k(X)=\langle X\rangle-\|D_k X\|_2^2$ for each catalogue mask. This is rational. Keep the empty node. A strictly increasing positive integer list $k_1,\ldots,k_m$ passes if, for each $i\le m$, the finite catalogue of level $k_i$ has at least one entry satisfying
$$
d+\|H-bI\|<2^{-i},\qquad T_{k_j}(X)<2^{-j}\quad(1\le j<i).
$$
The entries for different tests need not agree. Repeatedly delete nodes having no immediate surviving child, taking intersections at limit ordinals until stable. **Attainment holds exactly when the root survives.** This is a criterion in the given scalars with a fixed catalogue and no cell equations. It can be infinitary because branching is countable, so testing merely for arbitrarily deep nodes would be wrong.

Indeed survival is equivalent to an infinite branch. A countable tree stabilizes at a countable stage since each strict change removes a node, and a branch cannot lose a first node under deletion. If a minimizer exists, choose the budgets successively large enough to approximate it as in the consistency step, and ensure its own $T_{k_i}<2^{-i-1}$. Continuity of the finitely many earlier tail tests permits this recursion. Conversely on a branch pick any passing entries at successive depths. For all $i>j$ the squared distance of the mask to its level-$k_j$ averages is less than $2^{-j}$. The averages lie in a fixed bounded finite-dimensional set at each $j$. Thus the sequence is totally bounded in $L^2$ and a subsequence converges to an indicator (pass to a further almost-everywhere subsequence). The consistency and continuity estimates give the exact prescribed data and Hall matrix $bI$. This test allows arbitrary measurable cells, including nonsymmetric ones.

## A quantitative check on the known lower edge

For exact data write $A=\Gamma\chi\Gamma$, $B=\Gamma(\chi I)$ as in the question, $c=t/(1+ut)$, $D=E-I+cB$. Fourier projection shows $B$ symmetric with trace $\chi-f$. The two conditional means of $\operatorname{tr}E$ are $3m/f,3(1-m)/(1-f)$, exactly the two values of $\operatorname{tr}(I-cB)$ by the formula for $s$. Using $2\operatorname{tr}\operatorname{cof}E=(\operatorname{tr}E)^2-|E|^2+2|\operatorname{skew}E|^2$, $\langle\operatorname{cof}E\rangle=I$ by periodic integration by parts and $\langle\sigma|E|^2\rangle=3s$, one obtains
$$
6t(h-L)=\langle\sigma[(\operatorname{tr}D)^2+2|\operatorname{skew}D|^2]\rangle .
$$
Without the weight the right-hand average is $\|D\|_2^2$ by the gradient Fourier symbol. Since $D=tc(I+tA)^{-1}(A-u)B$, the result lies between $(tc/r)^2\|(A-u)B\|_2^2$ and $r(tc)^2\|(A-u)B\|_2^2$. Thus wherever $b=L$ the attainment test also detects the existence of an exact single-pole cell.

## Prior work on this problem

None

## Sources

[Official statement for PC-91683](https://openrsi.foundation/openrsi-physics/commons/p/PC-091683/)

- [Composite open problems](https://arxiv.org/abs/2611.29402v3)
- [Taylor, fixed-fraction bounds](https://airr.science/papers/ARR-2026-0WDZAS3J038ZSR0Y/versions/v1/)
