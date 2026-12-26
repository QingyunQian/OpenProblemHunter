# Almost every member of a six-party AME family has no flat product basis

**Answer to PC-12182.** No. Six parties of dimension eight suffice. In the family below the set admitting even one such basis has Haar measure zero and is closed. This is an existence proof by a rank estimate valid at every putative flat point. Comparing the number of equations with the number of unknowns alone would be insufficient.

## Two nested resources

Write $L=2k$ with $k\ge2$. Suppose $C$ consists of $B=q^k$ words in $[q]^L$ projecting bijectively onto any $k$ coordinates. Let $f$ be any AME state of $L$ parties of dimension $d$. In local dimension $D=qd$ form
\[
 \Psi(U)=B^{-1/2}\sum_{w\in C}|w\rangle\otimes f_w,\qquad
 f_w=\left(\bigotimes_{j=1}^L U_{wj}\right)f,\qquad U_{wj}\in SU(d).
\]
The coarse and fine factors are grouped at each site. All rotations are independent parameters. On tracing out any $k$ sites the coarse labels eliminate every cross term. The retained labels are uniform and their conditional fine states maximally mixed. Thus every member is AME. No restriction will be placed on how a candidate basis mixes coarse and fine indices.

**Claim.** Put $r=BLd(d-1)/2$ and $p=L(D^2-D)$. If $r>p$, the set of parameter choices admitting a flat product basis has codimension at least $r-p$ in the sense of Hausdorff dimension.

## Uniform differential estimate

Fix arbitrary ordered orthonormal bases at the $L$ sites, writing their product vectors as $e_y$. At a flat point write $\langle e_y|\Psi\rangle=D^{-L/2}e^{i\theta_y}$. Up to a common nonzero scalar the derivative of the list of probabilities in a state direction $v$ is the real operator
\[
 Tv=(\operatorname{Re}(e^{-i\theta_y}\langle e_y|v\rangle))_y .
\]
This operator has norm at most one for the real Hilbert metric.

At each $(w,j)$ take the following state tangent vectors, rescaling the rotation speeds by $\sqrt{Bd}$,
\[
 v_{wjH}=|w\rangle\otimes\sqrt d\, iH_j f_w,
\]
where $H$ ranges over a trace-orthonormal real basis of traceless Hermitian matrices. All these vectors together are orthonormal. Different words are orthogonal, within one site use the one-site marginal, and across two sites use the two-site marginal $I/d^2$ and tracelessness. This step uses $k\ge2$.

For one fixed $(w,j)$ project each basis vector at site $j$ onto the coarse component $w_j$, obtaining $a_y\in\mathbb C^d$ depending just on $y_j$. Contract $f_w$ against all the other similarly projected bras, leaving $b_y\in\mathbb C^d$ depending just on $y_{\ne j}$. Completeness gives
\[
 \sum_{y_j}a_y a_y^\dagger=I_d,\qquad
 \sum_{y_{\ne j}}\|b_y\|^2=1.
\]
For arbitrary $a,b$ and phase $\theta$,
\[
 \sum_H(\operatorname{Re}(e^{-i\theta}a^\dagger iH b))^2
 \ \ge\ \tfrac12(\|a\|^2\|b\|^2-|a^\dagger b|^2).
\]
Indeed rotate $a$ to $\|a\|e_1$. For each $\ell>1$ the two normalized off-diagonal Hermitian matrices joining 1 and $\ell$ read two orthogonal real quadratures of $e^{-i\theta} b_\ell$, each with scale $\|a\|/\sqrt2$. Dropping all other squares gives the estimate. The sum is invariant under real orthogonal changes of the Hermitian basis, so this rotation may be chosen separately for **every row**. The inequality includes $a=0$.

Summing in the order $y_j$ then $y_{\ne j}$, the first term inside the parentheses totals $d$ and the second totals one. Hence
\[
 \sum_H\|T v_{wjH}\|^2\ge d(d-1)/2.
\]
Summing over words and sites gives at least $r$. This is the squared Frobenius norm of a restriction of a contraction to an orthonormal frame. Every singular value is at most one, so its **real rank** is at least $r$. This avoids any assumption of statistical independence of probability equations or of their differentials across blocks.

## Eliminating the basis choice

Use the parameter manifold $M=SU(d)^{BL}$ and the product $P$ of $L$ ordered flag manifolds $U(D)/U(1)^D$ of total real dimension $p$. The probability map is smooth there because local column phases cancel. At every common zero of the probabilities minus $D^{-L}$, at least $r$ individual rows have independent differentials in the $M$ directions alone. Locally the joint zeros lie in the regular level manifold of those rows of dimension $\dim M+p-r$. Countably many such charts suffice. Smooth projection to $M$ cannot increase this Hausdorff dimension, using locally Lipschitz charts. This proves the claim, including for a continuum of possible bases. Compactness makes the projection closed. A successful basis would give exactly the common zero used above.

## Explicit small input

Take $L=6$, $q=4$, $d=2$. For $a,b,c\in\mathbb F_4$ use the four values of $a+bx+cx^2$ followed by $b,c$. Three evaluations determine a quadratic. Two evaluations plus $b$ determine $c$ since squaring is injective, and two plus $c$ determine $b$. One plus $b,c$ determines $a$.

For $f$ use the six-qubit wheel graph state with rim $0,\ldots,4$ and hub 5, with coefficients
\[
 2^{-3}(-1)^{\sum_{i=0}^4 x_i(x_{(i+1)\bmod 5}+x_5)}.
\]
For any cut put the hub on the row side. Its two row companions, up to reflection and rotation, are $(0,1)$ or $(0,2)$. With remaining columns in increasing order, the cross-adjacency rows (hub first) are respectively $(111,001,100)$ and $(111,101,110)$ over $\mathbb F_2$. Both have rank three. Internal edges only rephase rows or columns, and any two distinct rows have zero inner product by cancellation of a nontrivial character. This proves the AME property directly.

Now $B=64$, $D=8$, $r=384$ and $p=336$. The parameter dimension is 1152 and the admissible locus has dimension at most 1104. Thus almost every choice of the 384 qubit rotations gives a counterexample. Since the bad-for-flatness set is open and nonempty, even a choice with rational quaternion coordinates exists by stereographic density. No specific numerical rotation tuple is needed for the universal yes-or-no question.

## Cross-check without quotienting phases

Take instead $q=d=5$ with words given by the five evaluations of the quadratic over $\mathbb F_5$ followed by $c$. Any three entries determine the coefficients. The uniform superposition of this same list works for $f$ by the partial trace argument. Here $r=7500$ exceeds even the unreduced basis dimension $6\cdot25^2=3750$. Thus the obstruction is independent of the phase quotient. In contrast, if all block rotations are identical then one can undo them and flatten both minimal-support factors by Fourier changes on three sites in this second example. Dependence of the rotations on the entire coarse word is crucial.
