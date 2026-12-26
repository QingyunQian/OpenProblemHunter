# The full traintrack models agree at three loops and differ from four loops on

For the two **projective hypersurfaces in $`(\mathbb P^1)^L`$** of [Cao, He and Tang, Sec. 3, (3.8)–(3.11) and (3.24)](https://arxiv.org/pdf/2301.07834), my answer at generic fixed complex kinematics is

* $`L=3`$ — isomorphic, with equal cut forms after choosing the residue signs.
* $`L\ge4`$ — **not isomorphic as abstract varieties**.

The qualifier about the models matters. Further incidence resolutions, different compactifications of affine residue charts or smooth varieties obtained by birational modifications need not have the same isomorphism type. The obstruction below concerns the actual multiquadrics and says nothing against equality of particular periods.

## 1. Two transfers in the Klein space

Use $`E=\bigwedge^2\mathbb C^4`$ with $`r\cdot s`$ the volume coefficient of $`r\wedge s`$. The null quadric parametrizes lines in twistor space. Use homogeneous lifts so that the dual-coordinate pairing is the four-bracket, with affine infinity factors absorbed into the lifts. At one rung write $`a=a_0\wedge a_1`$, $`b=b_0\wedge b_1`$. For the two residual coordinates use

```math
\begin{aligned}
 P_z r&=(v\cdot r)v-z(a\cdot b)r,\qquad v=a+zb,\\
 T_w r&=(U\cdot r)V-(V\cdot r)U,\qquad
 U=(a_0+w a_1)\wedge b_0,\quad V=(a_0+w a_1)\wedge b_1 .
 \end{aligned} \tag{1}
```

Homogenize each to degree two. The two denominators are

```math
D_P=d\cdot P_L\cdots P_1 c,\qquad D_T=d\cdot T_L\cdots T_1 c
 \tag{2}
```

up to overall orientation signs. Indeed $`s\cdot P_z r`$ is precisely the quadratic substitution (3.4), (3.9) of the source with coordinates $`(1,z)`$. For the twistor line $`U+\beta V`$, the residue of two successive incidence factors eliminates $`\beta`$ with denominator the determinant of their coefficients in $`(1,\beta)`$. This is $`s\cdot T_w r`$ up to sign. The same operation iterates, also on the projective charts by homogenization. Here $`P`$ is self-adjoint and $`T`$ skew-adjoint. The common subleading form is the product of the affine differentials divided by the corresponding (2), times

```math
N=(c\cdot d)\prod_i(a_i\cdot b_i)
```

where subscripts in the product label rungs. Changing to the opposite affine chart on a parameter can change an orientation sign.

On a dense open set $`P_z`$ is a scalar times an orthogonal reflection. Each $`T_w`$ maps into a totally null 2-plane. The inputs from either end at a fixed rung are thus generically nonzero null vectors. For generic data the multiquadrics are reduced. In fact a repeated factor involving any variable would make its discriminant vanish identically. Holding the other variables general gives a one-rung quadratic with two distinct roots, as verified below.

## 2. Why the hypersurfaces cannot be isomorphic for $`L\ge4`$

**The coordinate pencils are intrinsic.** Let $`Y=(\mathbb P^1)^L`$ and $`X`$ be either hypersurface. Even in the presence of singularities, restriction gives $`\operatorname{Pic}(Y)\simeq\operatorname{Pic}(X)`$. Here are details. The complement of the ample divisor is smooth affine of complex dimension $`L`$, hence by the Andreotti–Frankel theorem has homotopy dimension at most $`L`$. By relative cohomology and duality

```math
H^k(Y,X;\mathbb Z)=H_c^k(Y\setminus X;\mathbb Z)
 \simeq H_{2L-k}(Y\setminus X;\mathbb Z)=0\quad(k<L).
```

This gives the isomorphism on $`H^2`$. The sequence with kernel $`\mathcal O_Y(-2,\ldots,-2)`$ for restriction of the structure sheaf and Künneth give $`H^1(\mathcal O_X)=H^2(\mathcal O_X)=0`$. Use the exponential sequence and projective GAGA.

For each $`i`$ there is a whole coordinate line of type $`i`$ on $`X`$. The three coefficients of its quadratic are sections of the same ample multidegree $`(2,\ldots,2)`$ on the other $`L-1`$ factors and have a common zero since $`L-1\ge3`$ (their intersection class is nonzero). Thus the nef cone is exactly the coordinate orthant. Any isomorphism must permute the primitive coordinate classes $`H_i`$. The full systems $`|H_i|`$ are the original pencils by restriction, since the kernel sheaf has an $`\mathcal O(-1)`$ factor and is acyclic. An abstract isomorphism therefore comes from permutations and projectivities of the ambient factors. The defining sections would then agree up to scalar.

**A slice invariant.** Fix one coordinate $`i`$ at a point of $`\mathbb P^1`$ and flatten the remaining polynomial into variable $`j`$ versus all other variables, for any $`j\ne i`$. This is a $`3\times 3^{L-2}`$ matrix. The existence of an ordered pair and slice with rank at most one is invariant under the above transformations. For $`D_P`$ take $`i=2`$, $`z_2=0`$, $`j=1`$. The rank-one operator $`P_{2,0}r=(a_2\cdot r)a_2`$ makes the polynomial a product in precisely these two groups.

For $`D_T`$ **no such pair and slice exist generically**. I give finite exact certificates for the bases of the argument and an induction. The bad locus for each ordered pair is closed in the data, since all $`2\times2`$ minors vanish at some point of a projective line and projection along that line is proper.

1. For $`L=4,5`$ the accompanying `check.py` gives an integer specialization tested modulo $`1000003`$. For reproducibility it uses `Random(593+L)` to take entries in $`[1,299]`$ for the two ordered pairs of four-vectors per rung, then for the two end lines. Take values $`0,1,-1`$ in each variable. These form a basis of evaluations on quadratics. In slot $`i`$ convert values $`A,B,C`$ back to twice the coefficients $`(2A,B-C,B+C-2A)`$. For each pair form all minors of the flattening as polynomials of degree at most four in that slot. The gcd is one and some quartic leading coefficient is nonzero for **all 12 and 20 pairs** respectively. This excludes roots over the algebraic closure, including infinity. A common projective root in characteristic zero at the given integral data would specialize to a root over the algebraic closure of the residue field by properness. These are finite algebraic checks, with no sampled slice assumption.
2. For $`L\ge6`$ there are two consecutive slots outside $`i,j`$, since deleting $`i,j`$ leaves at most three runs. Start with good data for the chosen pair after deleting those consecutive slots. Reinsert both using identical twistor frames to a surviving immediate neighbor $`k`$. Contract each of the inserted tensor slots by taking the coefficient of $`w^1`$. On the mixed four-space

```math
E_k=\operatorname{span}\{a_h\wedge b_l:h,l=0,1\}
```

of that frame the linear coefficient of $`T_w`$ squares to $`(a\cdot b)^2 I`$. Indeed substituting the four basis vectors in (1) gives opposite diagonal signs on $`a_0\wedge b_l`$ and $`a_1\wedge b_l`$. The adjacent output of $`T_k`$ lies in $`E_k`$ (use skew-adjointness if $`k`$ is on the right). The contraction thus recovers the shorter tensor up to a nonzero scalar. A rank-at-most-one slice would retain rank at most one after this contraction, a contradiction. Repeated data are used only as a witness outside a closed set.

The ordered pairs are finite in number and the parameter space irreducible. This proves the claimed generic obstruction even if the hypersurfaces have singularities.

## 3. Three loops — the change of surface

The pencil argument need not hold for surfaces. Put

```math
U_0=\langle a_1,b_1,c\rangle,\qquad V_0=\langle a_3,b_3,d\rangle
```

with rung labels here. These are general nondegenerate three-spaces. Conversely such spaces are spanned by three points of their null conics. The two end vectors $`P_1c,P_3d`$ parametrize their respective conics, and $`T_1c,T_3d`$ parametrize those of $`U_0^\perp,V_0^\perp`$. For the latter assertion (1) gives orthogonality to the three fixed vectors. These lifts are quadratic isomorphisms of $`\mathbb P^1`$ onto conics. For example, for the left lift $`r`$ with local parameter $`x`$, direct expansion gives

```math
\dot r^2=\begin{cases}
 -2(a_1\cdot b_1)(c\cdot a_1)(c\cdot b_1),&P,\\
 +2(a_1\cdot b_1)(c\cdot a_1)(c\cdot b_1),&T .
 \end{cases} \tag{3}
```

The constants are nonzero, so the three coefficients of each null quadratic are independent by their Gram matrix. The same holds on the right.

**Smoothness.** Both generic surfaces are smooth K3s. For clarity, vary the two end three-spaces independently, keeping the middle frames fixed. A point of each conic then ranges submersively over the four-dimensional null quadric by orthogonal transitivity. Away from $`z=0,\infty`$ the middle $`P_z`$ is a scaled isometry. The incidence of two orthogonal null points is smooth except where they coincide, a diagonal of codimension four in the product. A generic three-parameter family (two conic points and $`z`$) misses that diagonal by dimension, and the smooth incidence pulls back to a smooth generic member by generic smoothness. At $`z=0,\infty`$ the equation factors into two functions with simple roots. At a crossing the derivative in the middle parameter is $`-(a_2\cdot b_2)r\cdot s`$ for the two end lifts $`r,s`$, nonzero generically. Indeed these two points vary independently in the fixed null hyperplane section at that endpoint and need not be mutually orthogonal.

For the middle $`T_w`$, take the two contractions with $`U,V`$ in (1) of each end lift. Their two-by-two determinant is the equation. The zero pair for both lifts has codimension four at fixed $`w`$ (each lift lies in the intersection of two hyperplanes with the quadric). Hence it is avoided generically as before. At a determinant zero with one contraction pair nonzero, differentiating in the opposite lift gives a nonzero differential unless that lift lies in $`\mathbb P\langle U,V\rangle`$, by the tangent hyperplane of the null quadric. Even the union of these lines over $`w`$ has dimension only two and is avoided by a general end conic in the quadric. This proves generic smoothness for $`T`$ as well. Adjunction and the structure-sheaf sequence give trivial canonical class, connectedness and vanishing irregularity.

**Step A — replace the end conics.** Keep the middle $`P_z`$ and divide it by its scalar $`-z(a_2\cdot b_2)`$ to get an isometry $`R_z`$. At fixed general $`z`$ the two lifts $`u=R_z P_1c`$, $`v=P_3d`$ are orthogonal on the cut. Write $`U'=R_z U_0`$, $`V'=V_0`$. Through the isotropic two-space $`\langle u,v\rangle`$ take the maximal isotropic three-space $`W`$ of one fixed family. This is algebraic and unique in that family. In the Klein interpretation the two choices are all lines through the common point or all lines in the common plane of two intersecting lines.

The intersections of $`W`$ with $`(U')^\perp,(V')^\perp`$ give null lines $`u_*,v_*`$. In fact $`\dim(W\cap U')=1`$ since $`U'`$ is a nondegenerate ternary space and contains $`u`$, so its pairing with $`W=W^\perp`$ has rank two. The transposed pairing gives $`\dim(W\cap (U')^\perp)=1`$, and similarly for $`V'`$. For generic $`z`$ the complementary spaces are transverse, so $`u_*,v_*`$ recover $`W`$ in the chosen family. Repeating the construction gives the inverse. Taking $`R_z^{-1}u_*`$ on the left therefore gives a birational transformation to the model with both ends changed to $`T`$ and middle still $`P`$.

**Step B — replace the middle quadratic.** Fix the two new end lifts $`r,s`$. The binary quadratics $`s\cdot P_z r`$ and $`s\cdot T_w r`$ have the same discriminant. To check the identity take the middle frames as the two coordinate planes. The generic lines $`r,s`$ can be taken to be graphs of $`I`$ and $`\operatorname{diag}(p,q)`$ by changing bases on those planes. Direct substitution gives, up to signs, $`(z+p)(z+q)`$ and $`(p-q)w`$ in the affine charts. Both discriminants are $`(p-q)^2`$. This normal-form computation is invariant with the lifts restored. A frame change on the first plane of determinant $`h`$ and on the second of determinant $`k`$ multiplies the first discriminant by $`h^2k^2`$ by rescaling the two binary coordinates. For $`T`$ it makes a binary change of determinant $`h`$ and multiplies the polynomial by $`k`$, giving the same factor. Rescaling either end or the volume form also has matching weights. This proves the identity and the distinct-root assertion used above.

Identify the two quadratic extensions of the end-parameter field by equating their signed square roots of the discriminant. Explicitly, on affine charts with quadratics $`A z^2+Bz+C`$ and $`A'w^2+B'w+C'`$ identify $`2Az+B=\pm(2A'w+B')`$. This gives the second birational map. The composite extends to an **isomorphism** since smooth projective K3 surfaces are minimal surfaces of Kodaira dimension zero.

## 4. The normalized residue for the surface

Step B preserves the residue up to sign immediately from the derivative formula just given. For Step A we verify the factor, since a birational identification alone would only determine the holomorphic form up to a scalar.

Work relatively at fixed $`z`$ and wedge the answer with $`dz`$. Its removed reflection scalar is identical on both sides. For lifts $`u(x)`$ and $`v(y)`$ set $`\lambda_u=\sqrt{u_x^2}\,dx`$, $`\lambda_v=\sqrt{v_y^2}\,dy`$, using the pairing on $`E`$. The relative residue of $`\lambda_u\wedge\lambda_v/(u\cdot v)`$ on the incidence curve is, up to orientation,

```math
\frac{\lambda_u\lambda_v}{u\cdot dv}.
 \tag{4}
```

Here the quotient is of tensor powers of differentials along the curve, as is seen by eliminating $`y`$.

For the moving plane $`W`$, let $`\eta(e,f)=de\cdot f`$ on its local sections. This alternating form is tensorial since $`W`$ is isotropic. The two planes $`\langle u,u_*\rangle`$ and $`\langle v,v_*\rangle`$ in $`W`$ meet along a line with local lift

```math
h=A u+B u_* = C v+D v_* .
```

All coefficients are generically nonzero. Indeed in a fixed $`W`$ the two pairs of lines can be put in general position independently by its stabilizer acting as $`\mathrm{GL}(W)`$ on each choice of ternary space. The form $`\eta`$ vanishes on each of the two planes, by orthogonality of the fixed complementary spaces. Hence $`h`$ is in its kernel and $`dh\in W^\perp=W`$. Taking the norm square of $`dh`$ and using orthogonality gives

```math
A^2\lambda_u^2+B^2\lambda_{u_*}^2=0,\qquad
 C^2\lambda_v^2+D^2\lambda_{v_*}^2=0.
```

Terms involving derivatives of the coefficients vanish by nullity. Also $`\eta(u_*,v_*)=AC\,\eta(u,v)/(BD)`$. Thus the square of (4) is unchanged. By (3) the product of the squared velocity constants is unchanged too, since each end reverses its sign. This proves equality up to sign for the ordinary affine-coordinate residues, including the common factor $`N`$. The ratio is a rational function with square one and hence a constant sign. Fix the last residue orientation to give **pullback equal to the original form**. Equality extends over the smooth surfaces.

For the comparison with earlier cut models see [Traintrack Calabi-Yaus from Twistor Geometry](https://arxiv.org/abs/2005.08771) and [Cuts and Isogenies](https://arxiv.org/abs/2102.02769). I use the classical Andreotti–Frankel affine dimension theorem and uniqueness of the minimal model for smooth surfaces of nonnegative Kodaira dimension. The check file verifies the base cases for the pencil obstruction and independently tests the endpoint norm and discriminant identities.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
