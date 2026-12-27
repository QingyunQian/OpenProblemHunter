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

### An explicit two-root chart

Here are the six lines without a Gram factorization. Use the lower coordinate plane for point 0 and graphs of $`B_j`$ for points $`1,\ldots,5`$, with $`B_1=0`$, $`B_2=I`$. In the wedge pairing this makes $`s_{0j}=s_{12}=1`$ and $`s_{ij}=\det(B_i-B_j)=R_{ij}`$ for positive indices. Set, for $`3\le j\le 5`$,


```math
d_j=R_{1j},\qquad t_j=1+d_j-R_{2j},\qquad
L_{ij}=R_{ij}-d_i-d_j+t_it_j\quad(3\le i<j\le5).
```


These are the determinants, traces and mixed traces $`\operatorname{tr}(B_iB_j)`$ by polarization of the two-by-two determinant. Put


```math
\begin{aligned}
 a&=(t_3+\sqrt{t_3^2-4d_3})/2,& b&=t_3-a,\\
 c&=(L_{34}-bt_4)/(a-b),& h&=(L_{35}-bt_5)/(a-b),\\
 u&=t_4-c,& v&=t_5-h,\\
 w&=cu-d_4,& r&=L_{45}-ch-uv,\\
 x&=\frac{r+\sqrt{r^2-4w(hv-d_5)}}{2w}.
\end{aligned}
```


Then take


```math
B_3=\begin{pmatrix}a&0\\0&b\end{pmatrix},\quad
 B_4=\begin{pmatrix}c&1\\w&u\end{pmatrix},\quad
 B_5=\begin{pmatrix}h&x\\r-wx&v\end{pmatrix}.
```


Indeed diagonalization and residual diagonal conjugation set the displayed gauge. The conditions involving $`B_3`$ give $`c,h`$, the mixed trace of $`B_4,B_5`$ gives the lower left entry of $`B_5`$, and $`\det B_5=d_5`$ gives the last quadratic. Use $`E_1=\operatorname{diag}(0,0,1,1)`$ and the formula above (1) on $`(B_2,B_3),(B_4,B_5)`$ for $`E_2,E_3`$. This directly specifies the coefficients in (3). A common change of frame can take the lower plane back to a finite graph for the local cut calculation.

Start both square roots positive on positive real radicands at the example below. Elsewhere continue these germs along the chosen kinematic path, or initialize with half-arguments in $`(-\pi/2,\pi/2]`$ to start a new sheet. The first root orders the eigenbasis. With that order fixed the two signs of the second give the two lifts. The formulas apply on the open chart with distinct eigenvalues, nonzero off-diagonal entries of $`B_4`$ in that basis and nonzero last discriminant. A chart failure is handled by changing frame or relabeling for reconstruction and restoring pair order in (1).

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

A smooth quartic occurs generically. One proof is the explicit smooth example certified by `example.py`. After clearing denominators prime to 101, the four partial derivatives multiplied by degree-six monomials span the full degree-nine space modulo 101 (rank 220). A nonzero minor lifts to characteristic zero. Hence no common projective zero exists and smoothness holds on a nonempty Zariski open set. A smooth quartic is a K3 surface, with $`b_2=22`$ and a nowhere vanishing holomorphic form (2). In particular the column rank on $`F=0`$ is exactly three, since rank at most two would kill all first derivatives. Thus the dual flag projection introduces no indeterminacy in the generic smooth case.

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

To verify the basis independently, test the same tubes with $`X^a\Omega/G^{k+1}`$ for all $`0\le a_j\le2`$, $`|a|=4k`$. They give 21 characters indexed by $`a_j+1`$ for $`j<3`$ with all entries and their sum nonzero modulo four. Each character is multiplied by a nonzero scalar by the preceding calculation. Tube integration of these closed complement forms depends only on homology. The stated square character minor is nonsingular already modulo 101 with $`i=10`$, verified by exact elimination in `example.py`. The 21 cycles are primitive in the sense of being orthogonal to $`H`$, since they avoid $`X_3=0`$, and $`H^2=4`$ supplies the last direction. This proves independence over $`\mathbb Q`$ without requiring a unimodular basis. Formula (3) thus returns the full period vector including its algebraic relations, in the cut normalization of (2).

## 5. Continuation to the actual cut

### Point, scale and marking

In the chart of Section 1 use the following ordered tuple


```math
(R_{13},R_{14},R_{15},R_{23},R_{24},R_{25},R_{34},R_{35},R_{45})
=(3/2,3/4,9/4,5,3/4,9/4,4,11/2,9).
```


With both plus signs we get $`B_3=\operatorname{diag}(-1,-3/2)`$,


```math
B_4=\tfrac12\begin{pmatrix}3&2\\-3&-1\end{pmatrix},\qquad
B_5=\tfrac12\begin{pmatrix}3&-4\\3&-1\end{pmatrix}.
```


[example.py](example.py) reconstructs both lifts and checks the nine entries. The chosen quartic has degree-nine Jacobian rank 220 modulo 101. This is a second smooth example, distinct from the first coefficient test in that file. For conditioning, take $`F_*=4F`$ and $`m=4`$. The endpoint form $`m\operatorname{Res}(\Omega/F_*)`$ is exactly (2).

For the table, replace $`P`$ in (3) by $`P_*=F_*-G`$ and multiply the period series by $`m`$. This chooses a particular pencil and marking. The two straight segments in the $`z`$ plane are


```math
0\quad\longrightarrow\quad (1+i)/2\quad\longrightarrow\quad 1,\qquad F_z=G+zP_* .
```


The cycles in the table are the images of the specified Fermat cycles under this transport. No equality of period vectors for nonhomotopic paths is assumed. In particular the numbers below are obtained by continuation, with no substitution of $`z=1`$ into the starting power series.

At general kinematics, fix the chart and scales first, use the same waypoint if possible, and otherwise test waypoints $`(a+ib)/c`$ with $`a,b`$ integral, $`c`$ a positive integer, ordered by $`|a|+|b|+c`$ and then lexicographically. Use the first for which neither straight segment meets a zero of the homogeneous gradient resultant. Exclude waypoints 0 and 1 and paths passing through an endpoint in their interior. The forbidden set of waypoints is contained in finitely many lines, since $`G`$ is smooth. For local analytic functions keep a valid path fixed under small changes in the inputs. Changing charts or paths can change the marking.

### Exact path certificate

[path.py](path.py) makes a $`336\times220`$ matrix $`A_0+zA_1`$ of the coefficients of $`X^u\partial_j F_z`$ in degree nine, $`|u|=6`$. Multiply on the left by the fixed integer matrix $`U`$ of size $`220\times336`$ generated by `RandomState(4663).randint(-5,6,(220,336))` in NumPy. This just chooses linear combinations of rows. Define


```math
D(z)=\det\left(I+z(UA_0)^{-1}UA_1\right).
```


Nonvanishing implies smoothness since evaluation at a singular point would give a nonzero right null vector. Use $`D`$ itself on both segments.

On the two lines set $`z=(1+i)t`$ and $`z=1+(-1+i)t`$ respectively, $`0\le t\le 1/2`$. For each substitution take the resulting polynomial $`D(z(t))`$ and its coefficientwise conjugate. A real root would be common to both. Reduce the pair modulo 65537 using the two images $`i\mapsto 256,-256`$ throughout the construction, including the substitution. The program checks invertibility at the start, computes $`D`$ by Hessenberg similarity and the characteristic polynomial recurrence, and checks the leading coefficients and gcds. All denominators are units. Both polynomials retain degree 220 on both lines and each gcd has degree zero. Thus the resultants of these pairs are nonzero in characteristic zero. This certifies the specified paths without estimating the locations of nearby singularities.

### Period transport

Here is the finite system implemented in [gm.py](gm.py). For $`k=0,1,2,3`$ let $`Y_k`$ have the 21 cycle columns and one row per $`|a|=4k`$, the normalized tube periods of


```math
w_a X^a\Omega/F_z^{k+1},\qquad w_a=\sqrt{|a|!/\prod_j a_j!}.
```


At zero take the monomial integral from (3), including $`1/(64 k!)`$ and the phases and gamma factors. Multiply by $`w_a`$ and omit the outer volume multiplier and the power-series factor $`(-z)^k[X^a]P_*^k`$. Use $`mY_0`$ for the physical periods at the end. Differentiation on locally fixed tubes gives


```math
Y_k'=-(k+1)M_{P_*,4k}Y_{k+1},\qquad k=0,1,2 .
```


Here a row of $`M_{P_*,d}`$ expands $`w_aX^aP_*`$ in weighted monomials of degree $`d+4`$. To close the system, use every $`|u|=9`$ and index $`j`$. Let $`B(z)`$ expand $`w_uX^u\partial_j F_z`$ in the weighted degree-twelve basis, and $`R`$ expand $`\partial_j(w_uX^u)`$ in degree eight. The pole reduction is


```math
B(z)Y_3=R Y_2/3 .
```


This is integration by parts on the tubes. In homogeneous coordinates differentiate the contracted form $`(w_uX^u/F_z^3)\iota_{\partial_j}\Omega`$, whose total weight is zero. The derivative of the rational coefficient contributes the two terms of the identity after the Euler terms cancel. Along the smooth segments $`B`$ has full column rank by the certified degree-nine span multiplied by all cubics.

At each expansion point $`z_0`$ use a QR left inverse $`L`$ of $`B(z_0)`$. Brackets denote Taylor coefficients about $`z_0`$. Set $`Y_3[-1]=0`$ and iterate


```math
\begin{aligned}
 Y_3[\ell]&=L\left(RY_2[\ell]/3-B'(z_0)Y_3[\ell-1]\right),\\
 Y_k[\ell+1]&=-\frac{k+1}{\ell+1}M_{P_*,4k}Y_{k+1}[\ell]\quad (k=0,1,2).
\end{aligned}
```


This avoids inversion on a selected square subsystem with possible extra poles. The matrix $`L`$ is held fixed within each Taylor step.

### Accuracy and independent checks

The two runs use Taylor degrees 25 and 30, with maximum steps 0.23 and 0.18 times an empirical radius, clipped at the next target. For degree $`d`$ use the minimum of $`(\|Y_2[0]\|_\infty/\|Y_2[\ell]\|_\infty)^{1/\ell}`$ over $`d-4\le\ell\le d`$, using entrywise maxima. The second run also rescales both sides of the pole reduction by row factors running linearly from 0.6 to 1.4 before computing the left inverse. Each pass reaches $`z=1`$ directly in its last Taylor step.

For an independent topological check, set $`h(0),h(1),h(2),h(3)=1,-1,0,0`$ respectively, with arguments read modulo four. The primitive intersection matrix in these labels is


```math
C_{rs}=-\prod_{j<3} h(r_j-s_j)-\prod_{j<3} h(s_j-r_j).
```


Indeed the [Pham intersection formula in Looijenga, p. 6](https://webspace.science.uu.nl/~looij101/fermatperiod4.pdf#page=6) gives the coefficients of $`-\prod_{j=0}^3(1-g_j)`$ with $`g_3=(g_0g_1g_2)^{-1}`$. Expanding gives the two terms above. The matrix has signature $`(2,19)`$, with the orthogonal hyperplane supplying one further positive direction. With $`p`$ the column of 21 periods, the cup product uses $`C^{-1}`$ since $`p`$ is a covector on homology. Both runs give


```math
p^\dagger C^{-1}p\simeq 8848.73306,\qquad
 \frac{|p^tC^{-1}p|}{p^\dagger C^{-1}p}<10^{-10}.
```


These are the positivity and isotropy tests for a K3 holomorphic form. They use unrounded complex values. The code also tests the Fermat period against all first derivatives and checks nontrivial pairing at second order. The largest absolute change in any complex entry under refinement is below $`2\times10^{-8}`$. I estimate absolute accuracy of order $`10^{-7}`$ conservatively from these checks. This is a numerical estimate, with no claim of rigorous rounding. The path certificate and the analytic formulas are independent of this estimate.

### Periods of (2)

The second run gives the following values in the stated orientation and normalization. Imaginary parts below $`10^{-10}`$ in magnitude are printed as zero. Full reproduction instructions are in [README.md](README.md).

| Cycle label | Real | Imaginary |
|---:|---:|---:|
| 0 | -27.01334231 | -29.26022188 |
| 1 | 75.35970593 | 26.15351652 |
| 2 | -36.24396599 | 11.65163485 |
| 4 | 39.11573994 | 37.17856186 |
| 5 | -20.65016903 | 26.76312427 |
| 6 | -18.46557090 | -26.76312427 |
| 8 | 8.39576715 | 15.78737945 |
| 9 | -26.86133805 | -4.13574460 |
| 10 | -20.65016903 | -49.45678622 |
| 16 | 54.02668462 | 0.00000000 |
| 17 | -15.74580122 | 56.69923617 |
| 18 | -11.26754109 | 4.13574460 |
| 20 | -27.01334231 | 23.65641891 |
| 21 | -24.07734530 | -26.76312427 |
| 22 | -9.38262794 | -8.94737922 |
| 24 | -32.62511671 | 7.91833998 |
| 25 | 11.97494768 | -40.91185673 |
| 26 | 41.30033806 | 0.00000000 |
| 32 | 33.45997324 | 48.78089619 |
| 33 | -83.84325427 | -52.91664079 |
| 34 | 39.11573994 | 0.00000000 |
| H | 0 | 0 |

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
