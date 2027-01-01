# PC-91621 · Binary steering of centrally symmetric receivers by systems of bounded asymmetry

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can every pair of nonclassical systems exhibit steering with two binary measurements and no postselection?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091621/)

**Partial result**

Every nonclassical ordered pair with a centrally symmetric receiver and bounded-asymmetry measured state space admits steering by two ordinary binary measurements, with neither dimension bounded. On a centrally symmetric receiver whose centered state ball is non-Hilbert, asymmetric norming functionals give uniform reciprocity even for decompositions of diverging mass. This yields a stronger separation using two unit-sum coefficient pairs on the receiver. No finite-dimensional face or positive retract of that receiver is needed.

Central symmetry is imposed on the receiving system A. B needs bounded asymmetry, which includes all finite-dimensional measured systems. The unrestricted pair question remains open. The Hilbert case follows from the existing positive-retract theorem. The fixed-total strengthening is asserted for the non-Hilbert case.

## Theorem

Assume the nonclassicality hypotheses of the question, and suppose that

* $S(A)=H+D$ is centrally symmetric, with $D=-D$,
* some $\tau_0\in K=S(B)$ satisfies $\tau_0\ge a p$ for every $p\in K$ and a fixed $a>0$.

Then two binary measurements on $B$ of total $1_B$ steer $A$. Neither dimension is bounded. The second condition holds in particular for all finite-dimensional measured systems by taking an interior state.

There is a stronger conclusion if the centered state ball $D$ is not a Hilbert ball. In that case there are effects $e,f$ on $B$, signed observables $u,v\in[-1,1]_A$ with $H(u)=H(v)=0$, and an allowed state $T$ such that
$$
 T(W)<0,\qquad W=1\otimes1-u\otimes(e+f-1)-v\otimes(e-f). \tag{1}
$$
In a common positive table the four coefficients on $A$, in bit order $11,10,01,00$, would be $1-u,1-v,1+v,1+u$. Their evaluations would sum to $T(W)\ge0$. Dividing the coefficients by two gives two pairs each summing to the prescribed receiver unit. This extra restriction on the witness is independent of the unit requirement on the measurements.

The finite-receiver theorem in [3] allows precisely the stated hypothesis on $B$. Our contribution replaces its receiving-side argument in the centrally symmetric case, without requiring a finite-dimensional face or retract, and gives (1). We use the crossed form of [2] and the contact and quotient approach of [3].

## 1. Planar geometry on the receiver

Let $E=\ker(1_A)\subset A^*$, meaning the functionals that vanish on $1_A$. In the dual of the order-unit norm, $D$ is exactly its closed unit ball. In fact a centered observable $u$ has norm $\sup_{X\in D}|X(u)|$, by the state formula for the order-unit norm. Subtracting $H(u)1$ from any observable cannot increase its norm by central symmetry. The ball assertion now follows by separation from the weak-star compact convex set $D$. Equivalently, the dual unit ball is the convex hull of the states and their negatives, whose zero-mass section is $(D-D)/2=D$. We write $X(u)$ for evaluations and $\|X\|$ for the centered norm. The full dual cone consists of $tH+X$ with $t\ge\|X\|$.

On any finite-dimensional subspace of $E$, every norm-one linear functional is a limit of restrictions of centered signed observables of norm at most one. Their support function is exactly the ambient norm, proving this by finite-dimensional separation. This fact permits taking limits of evaluations on a fixed plane. No positivity-preserving extension of a whole plane is assumed.

Nonclassicality implies $\dim E\ge2$. If $E$ is Hilbertian, orthogonal projection onto a two-plane, with the mass coordinate unchanged, is a positive retraction onto a nonsimplicial disk cone. The bounded-asymmetry theorem of [3] on the disk receiver gives steering, since a refinement after inclusion would project to one on the disk. This proves the Hilbert case of the theorem.

Henceforth suppose $E$ is non-Hilbertian. There exist unit $X,Y$ and norming functionals $u_*,v_*$, with $u_*(X)=v_*(Y)=1$, for which
$$
 \kappa=u_*(Y)-v_*(X)\ne0. \tag{2}
$$
Indeed otherwise choose a norming functional for each nonzero $Z$ and multiply it by $\|Z\|$, calling the result $J_Z$ and setting $J_0=0$. The assumed symmetry $J_Z(Z')=J_{Z'}(Z)$ makes the pairing bilinear and positive definite with squared norm $\|Z\|^2$, impossible. We use only the restrictions of $u_*,v_*$ to the plane. Changing $Y,v_*$ to their negatives reverses $\kappa$.

A separate pair of unit $X,Y$ can be taken with $\|X+Y\|,\|X-Y\|<2$ and norming functional $u_*(Y)=0$ for $X$. In any normed two-plane take a smooth boundary point $X$ and $Y$ a unit tangent direction in the kernel of its unique norming functional. Equality in either triangle inequality would give a norming functional at $X$ of absolute value one on $Y$. Smooth points exist since a planar convex boundary locally given by a convex graph has differentiability points.

## 2. Contacts and peak rigidity

Assume (1) impossible. Thus $T(W)\ge0$ holds for all positive bilinear forms, by normalization. Choose $\tau\in K$ maximizing
$$
 \lambda=\inf\{\tau(e): e\in B_+,\ \|e\|=1\}.
$$
This maximum is attained by weak-star compactness and upper semicontinuity, $\lambda\ge a>0$, and $\tau\ge\lambda p$ for every state. Call a sequence of positive norm-one elements with $\tau(e)\to\lambda$ contacts. A peak is a state $p$ with $p(e)=1$. An approximate peak has $p(e)\to1$.

Any two approximate peaks $p,q$ of the same contacts satisfy $\|p-q\|\to0$. Otherwise choose effects $f$ distinguishing them by a fixed positive amount along a subsequence. Set
$$
 \rho=\lambda(p+q)/2,\quad \sigma=\tau-\rho,\quad \eta=\lambda(p-q)/2 .
$$
Both $\rho,\sigma$ dominate $\pm\eta$. Choose independent unit $X,Y$ in a two-plane of $E$ with $X$ extreme in its planar ball. For either sign use the positive map into $A^*$
$$
 T_\pm(z)=\tau(z)H+(\rho-\sigma)(z)X\ \pm 2\eta(z)Y.
$$
Indeed on positive $z$ the sum of the absolute coefficients on $X,Y$ is at most $\tau(z)$. For any such map of total mass one, (1) and the finite restriction property give
$$
 \|T_\pm(e+f-1)_{\rm cen}\|+\|T_\pm(e-f)_{\rm cen}\|\le1,
$$
where the centered part discards the multiple of $H$. Now $(\rho-\sigma)(2e-1)\to1$, $\eta(e)\to0$ and $\eta(1)=0$. Add the two inequalities and group the first term of one with the second of the other by the triangle inequality. Passing to a subsequence where $4\eta(f)\to t>0$ gives
$$
 \|X+tY\|+\|X-tY\|\le2 .
$$
Equality would express $X$ as a convex combination of two distinct unit vectors by normalizing the summands. This contradicts extremality. Thus peak rigidity holds under the restricted test (1).

## 3. Reciprocity without a mass bound

Let positive functionals on $B$ satisfy
$$
 y_0+y_1=y_2+y_3=\nu,\qquad
 L:=y_0(1-e)+y_1(e)+y_2(1-f)+y_3(f)\to0. \tag{3}
$$
Write $r=y_2(e)$ and $s=y_0(f)$. Then
$$
 r-s\to0, \tag{4}
$$
even if the masses diverge.

Indeed for the pair in (2) take the crossed map
$$
 T(z)=\nu(z)H+(y_2-y_1)(z)X+(y_0-y_2)(z)Y .
$$
It is positive, since for positive $z$ the two coordinates $\alpha=y_0(z)/\nu(z)$ and $\beta=y_2(z)/\nu(z)$ lie in the square and $|\alpha+\beta-1|+|\alpha-\beta|\le1$. A zero denominator gives the zero vector. Use the limiting restrictions $u_*,v_*$ in (1), taking this limit for each individual map. Put $m=\nu(1)$, $a_0=y_0(1)$ and $a_2=y_2(1)$. The centered coordinates of $T(e+f-1)$ and $T(e-f)$ in the $X,Y$ directions are, up to errors bounded by a constant times $L$,
$$
 (m-a_0-a_2+r+s,\ s-r),\qquad (r-s,\ a_0+a_2-r-s).
$$
Consequently $T(W)=\kappa(r-s)+O(L)$. Reversing the sign of $\kappa$ proves (4). The uniform error here uses absolute defects only.

## 4. Determinism at contacts

Suppose (3) holds with $\nu(1)$ bounded, $e$ a contact sequence, $y_0=a_0 p$ with $p$ a peak and $a_0$ bounded below by a positive constant. We claim
$$
 \min\{p(f),1-p(f)\}\to0 . \tag{5}
$$
Otherwise pass to a subsequence where $p(f)\to b\in(0,1)$.

First use the separate planar pair of Section 1 with $\|X\pm Y\|<2$ and $u_*(Y)=0$. Take actual centered observables $u,v$ approximating its norming restrictions with errors tending to zero. For the corresponding crossed map the preceding expansion and (4) give $T(W)\to0$. By the assumed impossibility of (1), $W$ lies in the norm closure of sums of positive products in the projective tensor norm. Otherwise continuous separation would give a positive bilinear form negative on $W$. Approximate $W$ to vanishing error by such sums $\sum_j z_j\otimes b_j$, normalizing $H(z_j)=1$ and dropping zero terms. This is possible since central symmetry gives $\|z\|\le2H(z)$ on positive $z$. Contracting by $H$ gives $\sum b_j\to1$ in norm. The crossed maps and the $y_i$ are uniformly bounded, so $\sum_j T(z_j,b_j)\to0$.

Here is the consequence for the square coordinates of $b_j$, weighted by $\nu(b_j)$. Put $c_j=X(z_j)$, $d_j=Y(z_j)$. Their moduli are at most one and $|c_j|+|d_j|\le\max\{\|X+Y\|,\|X-Y\|\}<2$ by testing on $z_j-1$. The normalized nonnegative cost
$$
 1+(\alpha+\beta-1)c_j+(\alpha-\beta)d_j
$$
has corner values $1+c_j,1+d_j,1-d_j,1-c_j$ in order $11,10,01,00$. At most one can vanish. Thus zero cost requires a corner and the vanishing of its assigned value. By compactness, assigning each term to the nearest corner gives vanishing total weighted coordinate error and vanishing total weighted assigned value. Indeed outside each fixed neighborhood of the zero set the cost is bounded below by a positive constant. The total weight is bounded.

Let $B'$ be the sum of the $b_j$ assigned to $11$. It is positive, uniformly bounded and satisfies
$$
 y_1(B'),y_3(B')\to0,\qquad y_0(B')-y_2(B')\to0,\qquad
 \liminf y_0(B')>0.
$$
For the last fact contract $W$ by $y_0$ and then by $H+Y$. This gives $s+o(1)$ since $u_*(Y)=0$ and $v_*(Y)=1$. In the product approximation the $y_0$ mass outside $11,10$ vanishes and the assigned value $1+d_j$ tends to zero in weighted sum at $10$. The remaining contribution is at most $2y_0(B')$.

Finally fix a small $t>0$ and replace $e$ by $e_t=(e+tB')/\|e+tB'\|$. Along the sequence
$$
 \|e+tB'\|=1+t p(B')+t\,o(1)
$$
in the iterated sense of first taking a limsup of the absolute divided error and then $t\downarrow0$. Indeed any maximizer of $e+tB'$ is an approximate peak of $e$ along a diagonal sequence with $t\to0$, so its distance to $p$ tends to zero. The norm estimate follows by evaluating at these two states. Thus the defects in (3) for $e_t$ are at most $O(L)+t\,o(1)$ in that same sense. The uniform estimate behind (4) forces $y_2(e_t)-s=O(L)+t\,o(1)$. Yet
$$
 \frac{y_2(e_t)-y_2(e)}t
 =\frac{y_2(B')-r p(B')+o(1)}{\|e+tB'\|}.
$$
The numerator stays positive and bounded away from zero because $r/a_0\to b<1$ and $y_2(B')=y_0(B')+o(1)$. This contradicts (4) after taking the iterated limits, proving (5).

## 5. Elimination of the measured state space

For clarity we give the remaining argument of [3, Sections 3–4] using the properties just established.

Choose finite convex averages $h_n$ of positive norm-one elements satisfying $h_n\le(\lambda+n^{-2})1$. Such elements with expectation strictly below $\lambda+n^{-2}$ cover $K$ by open sets. A finite subcover and separation of its compact convex evaluation image from the orthant with every coordinate at least $\lambda+n^{-2}$ give the average by a nonnegative normal. In this average discard terms with $\tau$-value above $\lambda+1/n$. They have total weight at most $1/n$. The positive slack of $h_n$ has norm at most $1/(\lambda n^2)$ by domination from $\tau$. Dividing retained weights by $\lambda$ gives contacts $e_j$ uniformly in $j$, with
$$
 \sum_j c_j e_j=1+o(1)\quad\text{in norm},\qquad
 \sum_j c_j\to1/\lambda .
$$

Choose peaks $p_j$. For any two contacts, use total $\tau$ and the two splits with first terms $\lambda p_i,\lambda p_j$. Equation (5) shows uniformly that $p_i(e_j)$ approaches $\{0,1\}$. Values approaching one imply peaks at vanishing norm distance by rigidity. Values approaching zero imply distance at least $1-o(1)$. Thus for large $n$ the relation $p_i(e_j)>1/2$ is an equivalence by the triangle inequality. Evaluating the displayed average at each representative shows each class has weight $1+o(1)$ uniformly, so the class count is eventually a fixed integer $k=1/\lambda$. Keep representatives $p_1,\ldots,p_k$ with contacts $e_1,\ldots,e_k$, giving $p_i(e_j)=\delta_{ij}+o(1)$. For any $x\in K$ some original contact satisfies $x(e)\ge\lambda-o(1)$.

If $\dim B^*\le k$, the evaluation matrix forces equality. In finite dimensions take limits of the representatives and of the sums of weighted effects within classes. These limiting effects sum to the unit and give barycentric coordinates for the limiting peaks, so $K$ is a simplex, a contradiction.

Otherwise let $J=\operatorname{span}\{p_1,\ldots,p_k\}$, varying with $n$, and take the weak-star quotient map $\pi:B^*\to B^*/J$. Its continuous linear functionals are the elements of $B$ vanishing on $J$. For such $h$ with $\max_K h=1$ put $m(h)=-\min_K h\ge0$, and let $r$ be the infimum of $m(h)$. Then $0\le r\le1$ by choosing the sign. Pass to one of the following two subsequences.

**Positive lower bound on $r$.** Support-function comparison yields $-r\pi K\subseteq\pi K$. Choose $h$ with $m=m(h)=r+o(1)$, a maximizer $x$, and $z\in K$ with $\pi z=-r\pi x$. Set
$$
 f=(h+m1)/(1+m),\qquad \nu=(rx+z)/(1+r).
$$
Then $x(f)=1$, $z(f)\to0$ and each $p_i(f)=m/(1+m)$ stays strictly away from both endpoints. Write $\nu=\sum_i t_i p_i$. The coefficients are bounded with $t_i\ge-o(1)$ by evaluating at the representative contacts and using the inverse evaluation matrix. Replace negative coefficients by zero, adding the same positive correction to the $z/(1+r)$ term of the other split. Some $t_i$ is bounded below by a positive constant along a subsequence. These splits satisfy (3) with $y_0=t_i p_i$, $e=e_i$, $y_2=rx/(1+r)$. This contradicts (5).

**Case $r\to0$.** For $L\ge1$ define
$$
 \gamma_L=\inf_{h|_J=0,\ \max_K h=1}\{\tau(h)+Lm(h)\}.
$$
It lies in $[\lambda,1+Lr]$ by testing $\tau\ge\lambda x$ at a maximizing $x$ after adding $m(h)1$ to $h$. Extract a subsequence with limits for all fixed dyadic $L$. The limits increase and are bounded by one. Hence one may take dyadic $L\to\infty$ sufficiently slowly that $\gamma_L\le1+o(1)$ and $\gamma_L-\gamma_{L/2}\to0$. Require also that $L$ times the maximal within-class peak distance, the off-class evaluations and the contact excess over $\lambda$ all tend to zero. For an $o(1)$-minimizer $h$ we have $Lm(h)\to0$ by comparing with $\gamma_{L/2}$. Write $m=m(h)$, take a maximizing state $x$ and put $f=(h+m1)/(1+m)$.

There is a positive $\xi$ of mass at most $L$ with
$$
 \gamma_L x+\xi=\tau+\sum_i a_i p_i.
$$
Indeed $\pi(\tau-\gamma_L x)$ belongs to the compact convex set $L\pi\operatorname{conv}(\{0\}\cup K)$. To check the lower supporting inequalities, for every $l$ vanishing on $J$ one needs $\tau(l)-\gamma_L x(l)\ge L\min_K l$. Normalize a positive maximum and use the defining infimum. If the maximum is zero, use $x(l)\le0$ and $L\ge1$. This avoids a closedness assumption on the cone generated by $\pi K$. Evaluating on $h$ now gives
$$
 0\le(1+m)\xi(f)=\tau(h)-\gamma_L+m\xi(1)\le o(1).
$$
The inverse evaluation matrix gives $\sum_i|a_i|=O(1+L)$.

Take an original contact $e$ with $x(e)\ge\lambda-o(1)$ and let its peak belong to class $i$. Split $a_j=a_j^+-a_j^-$ into nonnegative parts and put
$$
 y_2=\gamma_L x,\quad y_3=\xi+\sum_j a_j^- p_j,\qquad
 y_0=(\lambda+a_i^+)p_i,\quad
 y_1=\tau-\lambda p_i+\sum_{j\ne i}a_j^+p_j .
$$
These have the same total and satisfy (3), since $p_i(e)=1-o(1/L)$, the other representative evaluations on $e$ are $o(1/L)$, and all $p_j(f)=m/(1+m)=o(1/L)$. But $y_0(f)\to0$ while $y_2(e)\ge\lambda(\lambda-o(1))$, contradicting the unbounded-mass conclusion (4).

This proves (1) for every non-Hilbert centrally symmetric receiver under the stated measured-side assumption. Normalize the positive form at the units, which preserves strict negativity by the order-unit bounds. Combined with the disk retraction this proves the theorem. The case of general nonclassical systems remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091621/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879)

[1] [Proposal #15879](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879). Umekawa, Ono and Wen, [Every pair of non-classical systems is entangleable](https://arxiv.org/abs/2612.45218), for the generalized steering problem.

[2] Cao, [#16106](https://github.com/OpenRSI-Foundation/physics-commons/issues/16106) and [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md), especially the crossed tensor, contact argument and Section 6.3. Its central-symmetry argument in Section 6.2 concerns the measured side.

[3] Soga, [#16128](https://github.com/OpenRSI-Foundation/physics-commons/issues/16128) and [fixed proof](https://github.com/gawakkyu0603-bit/physics/blob/68a0fe59215fcc7f14e32452b46ab6437a432813/OpenRSI-Physics/physics-commons-pc91621/proof.md), especially Sections 1, 3 and 4. The contact clustering and penalized quotient below are Soga's method. [Scope review #16456](https://github.com/OpenRSI-Foundation/physics-commons/issues/16456).

## Prior work on this problem

[Cao #16106](https://github.com/OpenRSI-Foundation/physics-commons/issues/16106) treats finite pairs and includes central symmetry on the **measured** side. [Soga #16128](https://github.com/OpenRSI-Foundation/physics-commons/issues/16128) treats bounded asymmetry with finite receivers and extensions by faces or positive retracts. Here central symmetry is on the **receiving** side, with no finite-dimensional reduction hypothesis. Sections 2–4 supply a restricted witness for non-Hilbert receiver balls, and §5 uses Soga’s measured-side argument.
