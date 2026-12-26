# The wheel residue is a determinantal quartic with eleven effective periods

The following functions are given by convergent gamma series and analytic continuation. They specify all cycles of a rational homology basis, with a path in coefficient space specifying the marking. The effective rank for very general complex kinematics is **11**. Rank here refers to periods of the stated holomorphic form, not to the number of integrands with different numerators.

## 1. The quartic from nine ratios

Use complex dual coordinates in which a point is a $`2\times 2`$ matrix $`P`$, its line in $`\mathbb P^3`$ is the graph of $`P`$ and $`(P|Q)=\det(P-Q)`$. Take $`d^4P`$ to be the product of the four entry differentials. Use Poincaré residues with a positively oriented small circle divided by $`2\pi i`$ at each step. Fix the overall cut orientation as in (2) below. This specifies the constant, including the loop volume convention.

For each external pair $`(P_i,Q_i)`$, $`i=1,2,3`$, let $`E_i`$ project onto the first line's vector plane along the second. In matrix form this is

```math
E_i=\binom{I}{P_i}(P_i-Q_i)^{-1}(-Q_i\ \ I).
```

Define

```math
F(X)=\det[X,E_1 X,E_2 X,E_3 X],\qquad X=(X_0,X_1,X_2,X_3)^t.
 \tag{1}
```

The transverse residue, on $`F=0`$, is

```math
\eta=\operatorname{Res}_{F=0}\frac{\Omega}{F},
 \qquad
 \Omega=-\iota_{X\cdot\partial_X}(dX_0\wedge dX_1\wedge dX_2\wedge dX_3).
 \tag{2}
```

For instance, set $`X_3=1`$, choose any local root $`X_2`$ at fixed $`(X_0,X_1)`$ and use $`dX_0\wedge dX_1/F_{X_2}`$. The sign in (2) selects one of the opposite transverse residue orientations.

To use only cross-ratios, number the six external points $`0,\ldots,5`$ in pair order and write $`s_{ij}=(i|j)`$. Use the nine entries

```math
R_{ij}=\frac{s_{01}s_{02}s_{ij}}{s_{0i}s_{0j}s_{12}},
 \qquad 1\le i<j\le 5,\quad (i,j)\ne(1,2).
```

Complete this symmetric zero-diagonal Gram matrix with $`R_{0i}=R_{12}=1`$ for $`i>0`$. This is the normalization by six individual rescalings. Factor it over $`\mathbb C`$ in the nondegenerate wedge pairing on $`\bigwedge^2\mathbb C^4`$, using a chosen volume form. Each of the six vectors has zero norm, hence is a decomposable bivector giving the required line. This is an algebraic construction on the generic locus. A common projectivity changes $`F`$ and $`\Omega`$ by the same determinant factor in corresponding coordinates. The two components of orthogonal frame choice amount to projectivity and projective duality (the exterior square of $`\mathrm{SL}_4`$ covers $`\mathrm{SO}_6`$). Duality exchanges point and plane on the flag below, or transposes the matrix chart with appropriate bases. This exchanges transverse branches up to orientation. Choose one lift and continue the cycles with it.

## 2. Taking the additional residue

Write the three loop matrices as $`M,M+A,M+C`$. On $`\det A=\det C=0`$ use

```math
A=\binom{a}{b}(1,B),\qquad C=\binom{c}{d}(1,U).
```

The two rank-one residues give $`da\,db\,dB\,dc\,dd\,dU`$ up to orientation. For example the Jacobian $`a`$ in $`A_{12}=aB`$ cancels the derivative of the first determinant in $`A_{22}`$. Now

```math
\det(A-C)=-(ad-bc)(U-B).
```

Take one factor as the third cut and the other as the transverse residue. At $`U=B`$, $`(c,d)=t(a,b)`$ the remaining volume is $`d^4M\,da\,db\,dB\,dt`$ since $`dc=a\,dt`$ at fixed $`(a,b)`$. Equivalently put

```math
D=\binom{1}{L}(1,B),\quad K=\begin{pmatrix}0&k\\ l&h\end{pmatrix},
 \qquad M_i=K+x_iD .
```

Here $`x_2=x_1+a`$, $`x_3=x_1+ta`$, $`b=aL`$. The factors of $`a`$ cancel, giving

```math
dk\,dl\,dh\,dL\,dB\,dx_1\,dx_2\,dx_3 .
```

Thus the three lines belong to the pencil through the point and inside the plane

```math
X=\binom{I}{K}\binom{-B}{1},\qquad Y=(-L,1)(-K\ \ I),\qquad YX=0.
```

The Jacobian of $`(X_0,X_2,X_3,Y_0,Y_2)`$ in $`(k,l,h,L,B)`$ is a sign. This flag chart has $`X_1=Y_3=1`$.

Write $`\det(K+xD-P)=\alpha_P x+\beta_P`$. For the two external cuts in pair $`i`$, the first residue eliminates $`x_i`$ and the remaining denominator is

```math
\alpha_P\beta_Q-\alpha_Q\beta_P=-\det(P-Q)\,Y E_i X.
```

Indeed $`\alpha_P=(-L,1)(K-P)(-B,1)^t`$, and one expands $`\operatorname{adj}(P-Q)=\operatorname{adj}(K-Q)-\operatorname{adj}(K-P)`$. All three distance factors cancel the given numerator. At fixed $`X`$ the three remaining equations are affine in $`Y_0,Y_2`$. Eliminating these two variables by residues leaves their augmented determinant in the denominator, precisely $`F`$ up to sign, by expansion along $`X`$ in (1) with $`YX=0`$. Taking the last residue gives (2). The inverse parametrization solves $`YX=Y E_i X=0`$ and $`x_i=-\beta_{P_i}/\alpha_{P_i}`$ on these charts. Reordering the independent cut equations on the transverse stratum changes only orientation. This argument uses the local propagator equations, so no assumption on a global parametrization of the nine-cut threefold is needed.

## 3. Geometry and rank

A smooth quartic occurs generically. One proof is the explicit smooth example certified by `check.py`. After clearing denominators prime to 101, the four partial derivatives multiplied by degree-six monomials span the full degree-nine space modulo 101 (rank 220). A nonzero minor lifts to characteristic zero. Hence no common projective zero exists and smoothness holds on a nonempty Zariski open set. A smooth quartic is a K3 surface, with $`b_2=22`$ and a nowhere vanishing holomorphic form (2). In particular the column rank on $`F=0`$ is exactly three, since rank at most two would kill all first derivatives. Thus the dual flag projection introduces no indeterminacy in the generic smooth case.

The six original lines lie on $`F=0`$ since $`E_i X`$ is either $`X`$ or zero there. For every choice of two external pairs there are two common transversals meeting the four lines. To see this, three skew lines have a unique smooth ruled quadric, and the fourth cuts it at two points. These transversals also lie on the quartic. Their vector planes are preserved by both corresponding projectors, so the first column and those two columns are dependent. The six transversal lines are generically mutually disjoint. Within each choice this follows from the ruling. Between choices sharing one pair, a transversal is specified by one point on each of the two shared skew lines. The endpoints for the two choices generically differ on both lines, by varying the unshared pairs independently. The resulting spans are skew. Incidences with other original lines are likewise avoided generically.

Group the original lines by pair, and the transversal lines by the omitted pair. With $`H`$ the hyperplane, the intersection matrix is

```math
\begin{pmatrix}
 4&\mathbf 1^t&\mathbf 1^t\\
 \mathbf 1&-2I_6&C\\
 \mathbf 1&C&-2I_6
 \end{pmatrix},\qquad
 C=(J_3-I_3)\otimes J_2 ,
```

where $`J`$ is all ones. Its rank is 11. Self intersections use adjunction, and two distinct intersecting lines meet transversely. Consequently the Picard rank is at least 11.

Conversely the six ordered lines have $`24-15=9`$ moduli up to projectivity. The action is generically free, e.g. normalize the first three lines to zero, infinity and identity, after which simultaneous conjugation of the remaining matrices has only scalar stabilizer upstairs. A smooth quartic contains only finitely many lines (each is rigid with normal bundle of degree $`-2`$, in a projective scheme of lines). Thus our polarized moduli map has finite generic fibers. A polarized isomorphism is induced by a projectivity here, since the hyperplane system is complete. By local Torelli the local period image has dimension nine. The marked eleven algebraic directions impose eleven independent linear conditions on the K3 period quadric, leaving dimension $`20-11=9`$. Their span contains an ample class, hence is nondegenerate by the Hodge index theorem. The image therefore contains an open subset of this smaller quadric. A further rational class outside the span cuts a proper section, so the very general Picard rank is exactly 11.

It follows that the period functions span dimension 11 over constants, since this nondegenerate quadric spans the projectivization of an eleven-dimensional vector space. Equivalently at a very general fixed point the kernel on **rational** cycles has rank 11 by the $`(1,1)`$ theorem. These statements allow rank drops at special kinematics. They do not mean that integration at a single fixed point has eleven-dimensional image over $`\mathbb C`$.

## 4. Explicit basis and analytic functions

Use the Fermat deformation method (compare [Sertöz, Section 4](https://arxiv.org/pdf/1803.08068)). Put

```math
G=X_0^4+X_1^4+X_2^4-X_3^4,\qquad P=F-G,\qquad F_z=G+zP.
```

In $`X_3=1`$ let $`S`$ be the real positive octant patch $`\sum_{j<3}X_j^4=1`$ with orientation $`d(X_0^4)\wedge d(X_1^4)`$. Let $`g_j`$ multiply $`X_j`$ by $`i=\sqrt{-1}`$. Transport the closed cycles

```math
\Gamma_r=\left(\prod_{j=0}^2 g_j^{r_j}(1-g_j)\right) S,\qquad
 r_j=0,1,2,3
```

along any path from $`z=0`$ to $`z=1`$ avoiding singular fibers. Closure follows by cancellation at each coordinate face. Use the following 21 values of $`16r_0+4r_1+r_2`$, together with $`H`$:

```math
0,1,2,4,5,6,8,9,10,16,17,18,20,21,22,24,25,26,32,33,34 .
```


For a multi-index $`a=(a_0,a_1,a_2,a_3)`$ write $`A_j=(a_j+1)/4`$. The $`H`$ period vanishes. The other 21 periods are the continuations to $`z=1`$ of

```math
\boxed{
 \sum_{k\ge0}\frac{(-z)^k}{64\,k!}
 \sum_{|a|=4k} [X^a]P^k\,
 \frac{\prod_{j=0}^2
       i^{r_j(a_j+1)}(1-i^{a_j+1})\Gamma(A_j)}
      {\Gamma(1-A_3)}
 }\ . \tag{3}
```

Use zero for inverse gamma at a pole. The choice of sheet consists of the path and external lift. For a concrete continuation rule, find the finite zero set of the homogeneous gradient resultant of $`F_z`$. Take any polygonal path avoiding it and reexpand (3) by ordinary Taylor translation in steps shorter than half the distance to that set. Smooth proper transport ensures convergence on every such disk. The path is compact and has positive clearance. This prescription needs no unknown boundary periods, nor integration of a differential equation with unspecified constants.

For the proof integrate on a small fixed tube of $`\Gamma_r`$ at the Fermat point, divided by $`2\pi i`$. Its deformation computes the transported period for small $`z`$, and the geometric series in $`-zP/G`$ is uniformly convergent there. On the positive patch use $`X_j^4=s t_j`$, $`\sum t_j=1`$, $`s`$ circling 1. For a monomial the radial residue of the power $`(s-1)^{-k-1}`$ is the $`k`$th Taylor coefficient of $`s^{A_0+A_1+A_2-1}`$. The simplex integral gives

```math
\frac{1}{64}\frac{\prod_{j<3}\Gamma(A_j)}{\Gamma(\sum_{j<3} A_j)} .
```

The radial coefficient cancels the last gamma and introduces $`1/(k!\Gamma(1-A_3))`$ since $`\sum A_j=k+1`$. The patch rotations supply the phases in (3). The integrable coordinate singularities in the simplex are harmless since all $`A_j>0`$.

To verify the basis independently, test the same tubes with $`X^a\Omega/G^{k+1}`$ for all $`0\le a_j\le2`$, $`|a|=4k`$. They give 21 characters indexed by $`a_j+1`$ for $`j<3`$ with all entries and their sum nonzero modulo four. Each character is multiplied by a nonzero scalar by the preceding calculation. Tube integration of these closed complement forms depends only on homology. The stated square character minor is nonsingular already modulo 101 with $`i=10`$, verified by exact elimination in `check.py`. The 21 cycles are primitive in the sense of being orthogonal to $`H`$, since they avoid $`X_3=0`$, and $`H^2=4`$ supplies the last direction. This proves independence over $`\mathbb Q`$ without requiring a unimodular basis. Formula (3) thus returns the full period vector including its algebraic relations, in the cut normalization of (2).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
