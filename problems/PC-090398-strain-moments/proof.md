# Uniform ninth-power stability for two cubic strain spectra

We prove **yes** for [PC-90398](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90398). In fact on the normalized set where the larger Frobenius norm is 1, the **first nine center moments** suffice with a sixth-power bound. Homogeneity then resolves simultaneous shrinking and coalescence.

Xinglang Zhang and Zhiqing Cui give the formulation, the moment reduction and the obstruction to improving the exponent in [#3438](https://github.com/OpenRSI-Foundation/physics-commons/issues/3438) and their [supporting note](https://github.com/DelicateNorman/cubic-strain-spectra/blob/7d7ea4853beac57597ad5400343579116e85e750/proof.md). We need no matching enumeration or assumption of genericity. The new step is a uniform Lipschitz estimate in invariant coordinates, using divided differences which stay polynomial at zero separation.

## 1. Coordinates and measurements

Write $`p_i=P_{ii}`$, $`q_i=2P_{jk}`$ for the complementary pair. Conjugation acts by a common permutation of $p,q$ and arbitrary even sign changes of $q$. Indeed the induced sign triple has product one and all four possibilities occur. Multiplication of the conjugating matrix by $-I$ adjusts its determinant without changing the action.

Use the 24 **unnormalized** centers

$$
 b_1^2 p_1+b_2^2 p_2+b_3^2 p_3
 +i b_2 b_3 q_1+j b_3 b_1 q_2+ij b_1 b_2 q_3,
$$

where $b$ runs over the six permutations of an axis with multiplicities, and $i,j=\pm1$. Denote the sums of their $`k`$th powers for the second axis by $`M_k`$, for the first by $`N_k`$. Let $\epsilon$ be the largest discrepancy of $`N_2,N_3,N_4,M_2,\ldots,M_9`$ between two tensors.

There is a uniform estimate $`\epsilon\le C_0 E`$. Indeed for either axis take the difference of the two profiles and multiply by the product of all 48 quadratic denominators, keeping repetitions. The numerator polynomial has bounded degree and sup norm on $`[-2,2]`$ at most a fixed multiple of $E$, because actual centers lie in $`[-1,1]`$. Its coefficients obey the same estimate by finite-dimensional norm equivalence. The denominator is monic with bounded coefficients, so the first finitely many Laurent coefficients of the difference at infinity are $`O(E)`$ by formal division. In $`1/(1+(z-s)^2)`$ the coefficient at $z^{-k-2}$ is $`(k+1)s^k`$ plus lower powers, by expanding first in $`(z-s)^{-2}`$. Triangular inversion gives the assertion after the fixed axis rescalings.

Put $`c=\sum q_i^2/3`$, $`z_i=q_i^2-c`$. For centered triples $p,z$ use

$$
 A=\sum p_i^2/6,\quad C=\sum z_i^2/6,\quad
 U=\prod p_i,\quad V=\sum p_i z_i/3,\quad
 L=\sum p_i^2 z_i/3,\quad D=\sum p_i z_i^2/3,\quad W=\prod q_i.
$$

Thus $`K=\prod z_i=W^2-c^3+3cC`$. We will use four identities

$$
 VL-CU-AD=0,\qquad VD-CL-AK=0,
$$

$$
 L^2-UD=A(4AC-V^2),\qquad D^2-LK=C(4AC-V^2). \tag{1}
$$

These follow by substituting the centered triples. Also $`(N_2,N_3,N_4)/24=(3c,6W,21c^2-12C)`$. The exact polynomials $`M_2,\ldots,M_9`$ are the table **M** in [check.py](check.py), part of this proof. The routine **verify** checks every equality by polynomial expansion in the five free variables $`p_1,p_2,q_1,q_2,q_3`$, including (1) and the moment table. Thus the choice of polynomial representatives modulo relations is immaterial.

## 2. A uniform invariant estimate

Assume the larger Frobenius norm is one. We claim every invariant $A,c,C,U,V,L,D,W$ differs by $`O(\epsilon)`$ on this compact set, with no dependence on the separation of the pair. For $c,W,C$ this follows at once. By $`M_2=24(2018A+369c)`$ it follows for $A$ too. Denote half differences by $\delta$, and write unadorned letters for midpoints of invariant values. Let $t=\delta V$. The next three entries give

$$
 \delta U=k t+O(\epsilon),\quad\delta L=O(\epsilon),\qquad
 \delta D=d t+O(\epsilon),\quad
 k=\frac{21087}{25327},\quad d=\frac{-788029 A+335820 c}{11307}.
$$

Indeed their successive pivot coefficients on $U,L,D$ are nonzero constants, and all variables are bounded. The substitutions are also checked in **eliminate**.

Suppose the claim fails. There are pairs with $t\ne0$ and $`\epsilon/|t|\to0`$, including the possibility of exact coincident data. Pass to limits of midpoints and $t$, using the same notation for these limits. We have $`(A,c)\ne(0,0)`$ since the squared norm is $6A+3c/2$ in individual coordinates. For a polynomial $P$ define

$$
 [P]=\frac{P(U+kt,V+t,D+dt)-P(U-kt,V-t,D-dt)}{2t},
$$

with all other variables fixed and the quotient expanded **before** taking limits. This equals the limit of the actual differences divided by the original $2t$, because the errors in both arguments are $`O(\epsilon)`$ on a bounded set. In particular $`[M_j]=0`$ for $6\le j\le9$, and the four left-minus-right expressions in (1) have zero divided differences. This reasoning covers $t\to0$.

The latter equations say

$$
 L=Ad+Ck,\qquad D=-dV,\qquad dU=(2A+kd)V,\qquad (C-d^2)V=0. \tag{2}
$$

Let $P,Q,R,H$ be $`[M_6],[M_7],[M_8],[M_9]`$ in order. We give the rest of the algebra as a reproducible rational certificate. All gcds below are of homogeneous binary forms in $A,c$ over the rationals with constant denominators cleared. A constant gcd excludes a common nonzero projective root, including the point at infinity: in an affine chart a common algebraic root gives a common minimal-polynomial factor, and the point omitted by that chart gives a common coordinate factor.

1. Substitute $L=Ad+Ck$ into $Q=0$. Its coefficient of $C$ is a nonzero constant. Solve for $`C=C_0(A,c)`$ and put $`L_0=Ad+C_0k`$. In what follows substitute these values and $D=-dV$.
2. Form the matrix of the three homogeneous linear forms $`P,R,dU-(2A+kd)V`$ in $`(U,V,W)`$. Its determinant and $`C_0-d^2`$ have degrees 2 and 2 and gcd one. Thus if $V\ne0$, (2) forces the determinant to be nonzero, which is impossible. Hence $V=D=0$.
3. If $d\ne0$, (2) gives $U=0$ and $P$ then gives $W=0$. If $d=0$, the minor on the first two rows and columns $U,W$ and the form $d$ have degrees 1 and 1 and gcd one. Again $U=W=0$.
4. Finally use the **averages** of the second and third relations of (1), and $H=0$. Set $T=t^2$, $`K_0=-c^3+3c C_0`$. The three vanishing polynomials are

$$
 b_1=dT-C_0L_0-AK_0,\qquad
 b_2=L_0^2-kdT-A(4AC_0-T),\qquad
 b_3=H\big|_{U=V=D=W=0,\ C=C_0,\ L=L_0,\ t^2=T}.
$$

They are linear in $T$. The two resultants of $`b_1`$ with $`b_2,b_3`$ in $T$ have degrees 5 and 4 in $A,c$ and gcd one. A common finite $T$ forces both resultants to vanish even if leading coefficients degenerate, a contradiction.

For the exact finite calculations run **python3 -B -O check.py** with SymPy 1.14.0. [Output](check.txt). The routine constructs the divided differences, checks the relation substitutions, the linear matrix reconstruction and the last two averages, then checks the three gcds by exact arithmetic. This completes the proof of the claim.

## 3. Lifting back to a single orbit

The invariants control the first three power sums of any unit projection of the three points $`(p_i,z_i)`$ with error $`O(\epsilon)`$ uniformly in direction. Indeed the first sum vanishes, the second uses $A,C,V$, and the third uses $U,L,D,K$, since the sum of cubes of a centered triple is three times its product.

Choose one unit direction for which each of the nine cross differences between the two triples projects to magnitude at least $1/20$ of its length. For each nonzero vector the forbidden fraction of directions is $`2\arcsin(1/20)/\pi`$, so their union cannot cover the circle. By Newton identities the two monic projected cubics have corresponding coefficients within $`O(\epsilon)`$. Their roots can be matched within $`O(\epsilon^{1/3})`$ including multiplicities. To see this interpolate the coefficients by a segment. All roots stay bounded, and at each root along the segment the initial polynomial has modulus $`O(\epsilon)`$. Thus the roots stay in a union of three disks of that radius order about the initial roots. Each connected component has diameter of the same order and constant root count by continuity of roots as a multiset. Exact equality of coefficients works directly.

The chosen direction therefore gives one common permutation matching $p,z$ to $`O(\epsilon^{1/3})`$. Matching $`q_i^2=z_i+c`$ gives magnitudes to $`O(\epsilon^{1/6})`$. If sign parity prevents simultaneous alignment, either a zero permits free choice or the two products have opposite signs. In the latter case both products are $`O(\epsilon)`$, so one matched pair has magnitudes $`O(\epsilon^{1/6})`$ by choosing a component of size $`O(\epsilon^{1/3})`$ in one triple. Place the sign discrepancy there. This proves $`d^6\le C_1\epsilon`$ for normalized pairs (large errors are harmless by boundedness).

## 4. Uniform scaling

For any pair in the unit ball let $s$ be the larger norm and divide both tensors by $s$ unless both vanish. Each moment discrepancy on this normalized pair is at most $`C_0 E/s^9`$ by homogeneity, since $s\le1$. Hence

$$
 d(P,Q)^6 s^3\le C_1 C_0 E(P,Q),\qquad
 d(P,Q)^9\le 8 C_1 C_0 E(P,Q)
$$

using $`d(P,Q)\le2s`$. This supplies the requested endpoint without any floor on signal size or on individual line separations. The sharpness example is due to the proposers.
