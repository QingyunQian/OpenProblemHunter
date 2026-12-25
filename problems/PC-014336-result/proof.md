# Every symmetric four-qubit PPT state with two-qubit transpose rank at most seven is separable

The entire (5,7,7) family, including nongeneric kernels. More generally the two-qubit partial transpose having rank at most seven suffices under the PPT assumptions of the card.

Every state in the proposed family is a mixture of exactly seven symmetric pure product states in a shortest decomposition. There are no entangled exceptions. The decomposition is unique up to trivial changes when the two balanced kernel equations are coprime. When they have a common factor, there are infinitely many minimal decompositions. The proof uses the one-qubit transpose to obtain positivity on a finite algebra in the first case, and separates a circle from at most two residual points in the second.

## Theorem

Suppose a four-qubit state is supported on the symmetric subspace and is PPT across every cut. Write $`r_i`$ for the rank after transposing $`i`$ qubits. If $`r_2\le7`$, then the state is fully separable.

For $`(r_0,r_1,r_2)=(5,7,7)`$, its minimum length as a mixture of pure products is seven. We also determine when this decomposition is unique, identifying equal rays and allowing permutations and splitting of identical terms.

## 1. Two moment matrices

Use two formal binary vectors $`u=(u_0,u_1)`$ and $`v=(v_0,v_1)`$. Let $`R_{ab}`$ be the complex polynomials homogeneous of degree $`a`$ in $`u`$ and $`b`$ in $`v`$. The involution $`*`$ conjugates coefficients and exchanges $`u,v`$. In the computational basis the entries of $`\rho`$ are $`m_{ij}`$ whenever the row and column strings have weights $`i,j`$. This uses symmetric support on both sides. Define the Hermitian functional on $`R_{44}`$ by


```math
L(u_0^{4-i}u_1^i v_0^{4-j}v_1^j)=m_{ij}.
```


A positive sum of evaluations at $`(u,\bar u)`$ gives exactly a sum of projectors on $`u^{\otimes4}`$. Normalizing each vector multiplies its weight by $`\|u\|^8`$, and the resulting weights sum to one by the trace. Conversely, any positive product decomposition of a symmetric-supported state has every product vector in that subspace, so its four factors are proportional.

For $`a+b=4`$ define the form $`H_{ab}(P,Q)=L(P^*Q)`$ on $`R_{ab}`$. Its Gram matrix is the transpose of the compressed partial transpose on $`b`$ qubits up to positive diagonal factors. To see this, label an index by weights $`(i,j)`$ on the $`a,b`$ blocks. The partially transposed entry for row $`(i,j)`$ and column $`(k,l)`$ is $`m_{i+l,j+k}`$. The form in the corresponding monomials gives $`m_{j+k,i+l}`$. Repeating equal rows and columns recovers the full computational matrix after transposition. Thus $`H_{31}`$ and $`H_{22}`$ are positive semidefinite of ranks $`r_1`$ and $`r_2`$.

The nine-dimensional space $`R_{22}`$ has at least two independent null vectors for $`H_{22}`$. The kernel is invariant under $`*`$, since $`L(PP^*)=L(P^*P)`$. Choose independent self-adjoint kernel polynomials $`p,q`$ by taking real and imaginary parts under this involution. Positivity gives


```math
L(p R_{22})=L(q R_{22})=0. \tag{1}
```


The task is to deduce positive evaluations from these equations without assuming anything about their common zeros.

## 2. Two elementary algebra facts

### Interpolation with multiplicities

Let $`P,Q`$ be coprime of bidegree $`(d,d)`$, with $`d=1`$ or $`2`$. In each use both polynomials are self-adjoint. Choose coordinates respecting $`*`$ in which their common zeros on $`\mathbb P^1\times\mathbb P^1`$ have $`u_0v_0\ne0`$. This is possible because the intersection is finite. In any affine chart coprimality gives a polynomial combination equal to a nonzero polynomial in the first variable alone by the univariate Euclidean algorithm over its rational function field and clearing denominators. Over each root at least one polynomial in the second variable is nonzero, since otherwise there is a common vertical factor. The four charts suffice. A linear form and its conjugate can now avoid the two finite sets of coordinates.

Write $`x=u_1/u_0`$, $`y=v_1/v_0`$, and let hats mean dehomogenization at $`u_0=v_0=1`$. Put


```math
B=\mathbb C[x,y]/(\widehat P,\widehat Q),\qquad x^*=y .
```


In the following degrees the map $`R_{ab}\to B`$ is onto with kernel $`P R_{a-d,b-d}+Q R_{a-d,b-d}`$, interpreting negative degrees as zero.

* Both $`a,b\ge2d-1`$.
* For $`d=2`$, also $`(3,1)`$ and $`(1,3)`$.

Here $`\dim B=2d^2`$. The algebra need not be reduced.

**Proof.** Denote the quotient of $`R_{ab}`$ by the indicated subspace by $`D_{ab}`$. The only relations $`PU+QV=0`$ are multiples of $`(Q,-P)`$ by coprimality. Therefore


```math
\dim D_{ab}=(a+1)(b+1)-2(a-d+1)_+(b-d+1)_+
 +(a-2d+1)_+(b-2d+1)_+,
```


where $`t_+=\max(t,0)`$. This gives $`2d^2`$ throughout the listed degrees.

When $`a,b\ge2d-1`$, multiplication by $`u_0`$ to the next quotient is injective. Indeed suppose $`u_0 W=PU+QV`$. At $`u_0=0`$, after removing powers of $`u_1`$, the restrictions $`P_\infty,Q_\infty`$ are coprime binary forms in $`v`$ because no common zero is on that line. Thus $`(U_\infty,V_\infty)=(Q_\infty,-P_\infty)T(v)`$, where $`T`$ has degree $`b-2d`$ or vanishes. Subtract $`(Q,-P)u_1^{a+1-2d}T(v)`$ from $`(U,V)`$. Both entries are now divisible by $`u_0`$. Cancellation proves injectivity. The same argument applies to $`v_0`$. The maps are isomorphisms by dimension. For $`(3,1)`$ with $`d=2`$, multiply twice by $`v_0`$ to reach $`(3,3)`$. At each step the restricted relation has coefficients of degree one in $`u`$, too small for a nonzero relation between coprime quadratics. The dimensions at $`(3,1),(3,2),(3,3)`$ are all eight. Exchange the variables for $`(1,3)`$.

These isomorphisms identify the displayed quotients with $`B`$. Indeed every affine polynomial can be homogenized in sufficiently high degrees, and an affine ideal relation homogenizes after multiplying the original form by sufficiently high powers of $`u_0,v_0`$. Injectivity lets us cancel all such powers. This proves the assertion.

### Positive functionals on the quotient

On a finite-dimensional commutative complex algebra with involution, a functional $`\mu`$ positive on all $`b^*b`$ is a positive sum of distinct star-preserving characters. Their number is the rank of its Gram form. For a proof, the null space $`K`$ is an ideal, since for $`b\in K`$ one has $`\mu((cb)^*d)=\mu(b^*c^*d)=0`$ for all $`c,d`$ by Cauchy–Schwarz. It is star-invariant by commutativity. On the quotient by $`K`$, multiplication by $`b^*`$ is the adjoint of multiplication by $`b`$. These commuting normal matrices are simultaneously diagonalizable. The class of $`1`$ is cyclic, so each joint eigenspace has dimension one and receives nonzero weight from this vector. Its squared projection lengths are the desired weights. This also proves the assertion for nonreduced algebras, with the zero functional interpreted as an empty sum. In $`B`$ the characters evaluate at $`x=z,y=\bar z`$ because they respect the involution.

## 3. Coprime kernel equations

Take $`P=p,Q=q,d=2`$ if $`p,q`$ are coprime. Equation (1) and interpolation at $`(4,4)`$ say that $`L`$ factors through a functional $`\lambda`$ on $`B`$. Every $`b\in B`$ has a representative $`U\in R_{31}`$, so


```math
\lambda(b^*b)=L(U^*U)\ge0 .
```


This is where positivity of the one-qubit transpose enters. Surjectivity implies that the Gram rank on $`B`$ is exactly $`r_1`$. We get a positive representation with $`r_1`$ terms, valid even at a multiple intersection. Conversely, (1) forces every positive representing measure to be supported at common zeros by testing $`p^*p`$ and $`q^*q`$. All those zeros are in the chosen chart. Their weights are unique since the quotient separates distinct points (use ordinary polynomial interpolation in $`x`$) and $`R_{44}`$ maps onto it. For $`(5,7,7)`$ this proves the unique seven-term assertion.

## 4. A common factor, including degenerate intersections

The greatest common divisor of $`p,q`$ is bihomogeneous and fixed up to scale by $`*`$. Indeed factors of a bihomogeneous polynomial are bihomogeneous by comparing highest and lowest degrees in each group of variables. The involution exchanges the bidegrees, so the gcd has equal degrees. Since $`p,q`$ are independent, a nonconstant gcd must have bidegree $`(1,1)`$. Choose its phase so that it is self-adjoint and write


```math
p=hP,\qquad q=hQ,\qquad h=h^*,\quad P=P^*,\quad Q=Q^* .
```


Now $`P,Q`$ are coprime of bidegree $`(1,1)`$. Use Section 2 with $`d=1`$ for this pair, so $`\dim B=2`$. We do not assume that $`h`$ is invertible on their intersection.

By (1), $`L(h\,\cdot)`$ on $`R_{33}`$ descends to a functional $`\lambda`$ on $`B`$. Set $`\mu(b)=\lambda(\widehat h b)`$. For any representative $`U\in R_{11}`$ of $`b`$,


```math
\mu(b^*b)=L((hU)^*hU)\ge0.
```


By Section 2 write $`\mu=\sum_{i=1}^r\beta_i\,\mathrm{ev}_{z_i}`$ with $`\beta_i>0`$ and $`r\le2`$. Crucially $`\lambda`$ also vanishes on the null ideal $`K`$ of $`\mu`$. Indeed if $`b\in K`$ then $`hU`$ is null for $`H_{22}`$, so $`L(hU W)=0`$ for every $`W\in R_{22}`$. Choose $`W=u_0^2v_0^2`$ to get $`\lambda(b)=0`$.

The quotient $`B/K`$ is the algebra of functions on the $`r`$ active points. This follows from the character description and interpolation. Consequently $`\lambda`$ is a linear combination of those same evaluations. The equation $`\mu=\lambda(\widehat h\,\cdot)`$ shows that $`h_i=\widehat h(z_i,\bar z_i)`$ is real and nonzero at every active point and that the coefficients of $`\lambda`$ are $`\beta_i/h_i`$. Thus


```math
L_0=L-\sum_{i=1}^r\frac{\beta_i}{h_i^2}\,\mathrm{ev}_{z_i}
 \quad\text{on }R_{44},\qquad L_0(h R_{33})=0,
\tag{2}
```


where evaluations of homogeneous polynomials in this chart use $`(1,z_i)`$ and its conjugate. In particular the subtraction is well defined even when the original intersection has a point on $`h=0`$ or a nontrivial nilpotent.

The balanced form for $`L_0`$ is still positive. Given $`W\in R_{22}`$, interpolate $`U\in R_{11}`$ so that $`W-hU`$ vanishes at all active points. This is possible by the surjectivity at $`(1,1)`$ and $`h_i\ne0`$. Then


```math
L_0(W^*W)=L_0((W-hU)^*(W-hU))=L((W-hU)^*(W-hU))\ge0.
```


No positivity assumption on the other two residual matrices is needed.

## 5. The part on the Hermitian curve

A real rescaling and an invertible change in $`u`$ together with its conjugate in $`v`$ reduce the nonzero Hermitian form $`h`$ to one of three types by diagonalization. Such changes preserve Gram positivity, ranks, and positive representability, with weights renormalized as needed.

* For $`h=u_0v_0+u_1v_1`$ we have $`L_0(h^4)=0`$. In fact $`h^4=\sum_{i,j=0}^2\binom2i\binom2j M_{ij}^*M_{ij}`$, where $`M_{ij}=u_0^{2-i}u_1^i v_0^{2-j}v_1^j`$. Thus the balanced form vanishes and so does $`L_0`$, since these Gram entries span $`R_{44}`$.
* For $`h=u_1v_1`$ every monomial in $`R_{22}`$ except $`u_0^2v_0^2`$ has its square under $`*`$ divisible by $`h`$. Its row vanishes by positivity. Hence $`L_0`$ is a nonnegative multiple of evaluation at $`(1,0)`$.
* For $`h=u_0v_0-u_1v_1`$, (2) identifies the moment at $`(i+1,j+1)`$ with that at $`(i,j)`$, so the moments are $`c_{i-j}`$ for frequencies from $`-4`$ to $`4`$. On $`R_{22}`$ choose one monomial for each exponent difference $`-2,-1,0,1,2`$. Their Gram matrix has entries $`c_{t-s}`$ for row $`s`$ and column $`t`$. All other rows just repeat. It is positive semidefinite.

For the last case realize this matrix by vectors $`v_{-2},\ldots,v_2`$ spanning a space of dimension $`D\le5`$. The shift $`v_j\mapsto v_{j+1}`$ on the first four is a well-defined isometry onto the span of the last four by Gram equality. Extend it to a unitary $`U`$. Now $`c_t=\langle v_{-2},U^t v_{-2}\rangle`$ for $`0\le t\le4`$, and the negative frequencies follow by conjugation. The spectral theorem yields at most $`D`$ point evaluations at spinors $`(1,z)`$ with $`|z|=1`$ and positive weights. This represents every entry of $`L_0`$.

Together with (2) there are at most $`2+5=7`$ terms. Any pure product mixture needs at least $`r_2`$ terms by rank after partial transpose. Thus if $`r_2=7`$ in this branch, there are two off-curve points and the circle Gram matrix has full rank five. The other two Hermitian types are impossible at this rank.

In the full-rank circle case there are infinitely many minimal decompositions. The isometry between the two four-dimensional spans admits a freely chosen phase on their one-dimensional complements. Distinct extensions give distinct spectral measures for $`v_{-2}`$. Indeed the measure determines all inner products $`\langle v_j,Uv_2\rangle`$ using the powers of $`U`$ applied to $`v_{-2}`$. These determine $`Uv_2`$ in the fixed five-vector basis, and hence determine the extension. The two other atoms remain fixed off the circle. This finishes the dichotomy and the theorem.

## 6. Explicit examples and reproducibility

The following sums of pure projectors are unnormalized. Normalize by the total trace. An affine point $`z`$ denotes the spinor $`(1,z)`$.

1. Take $`z\in\{1,i,-1,-i,2,2i,-2,-2i\}`$. Remove $`-2i`$ and use unit weights on the remaining seven. Two coprime kernel equations in affine notation are $`(xy-1)(xy-4)`$ and $`x^2-y^2`$. The ranks are $`(5,7,7)`$. Keeping all eight points gives $`(5,8,7)`$.
2. Take $`0,2`$ and the vertices of any regular pentagon on the unit circle, again with unit weights. Here $`h=xy-1`$ and the residual equations are $`x-y`$ and $`xy-x-y`$. The ranks are $`(5,7,7)`$. Rotating the pentagon preserves all frequencies through four.
3. To test interpolation in a nonreduced case, use $`xy(xy-1)`$ and $`x^2-y^2`$. There are four simple points on the unit circle and a multiple point at zero. Locally at zero the relations are $`xy=0`$ and $`x^2=y^2`$, giving the basis $`1,x,y,x^2`$. Besides the four ordinary circle evaluations, the four coefficient functionals at zero are the constant, the two linear coefficients, and the sum of the pure quadratic coefficients. These eight functionals have full rank in all three interpolation spaces. Assigning positive unit weights to just the five distinct points gives a lower-rank example.

For a hand check of the first example, the eight points are all distinct intersections and hence give eight independent evaluations in bidegree $`(3,1)`$ by Section 2. In bidegree $`(2,2)`$ the four angular frequencies modulo four have respective dimensions $`2,2,1,2`$ on the two rings. For frequency zero use $`1,xy`$, for frequencies $`\pm1`$ use $`x`$ or $`y`$ times these two functions, and for frequency two the two monomials $`x^2,y^2`$ agree. The only row relation therefore compares the two alternating ring sums after scaling each by the inverse squared radius. It uses every point, so any seven rows are independent.

On the pentagon the five consecutive angular frequencies in bidegrees $`(2,2)`$ and $`(3,1)`$ give rank five. The two off-circle points add two independent rows in both cases, as can be seen by restricting to $`h R_{11}`$ and $`h R_{20}`$, respectively. In both examples the original rank is five by the ordinary Vandermonde determinant.

Affine polynomials are homogenized in their indicated bidegrees. The anti-self-adjoint equations can be multiplied by $`i`$ without changing the ideal.

Run [check.py](check.py) under Python 3.10 or later and compare to [output.txt](output.txt). The script constructs the full computational matrices and partial transposes, compares them to the moments, and computes ranks by exact rational elimination on realified Gaussian integer matrices. It checks the kernel equations, dimensions of their degree $`(4,4)`$ spans and the multiple-point interpolation test. The examples illustrate the general proof and do not presume that sampling can settle genericity.

## Additional derivation, 25 December 2026

### Checking the choice of moment space before using positivity

On the two-ring configuration the balanced space has nine monomials but two independent kernel equations. Its rank is seven even with all eight geometric points present. Thus testing only that rank cannot decide whether the length-eight quotient carries positive weights. The new test compares the same eight evaluations at $`(2,2),(3,1),(1,3)`$, obtaining $`7,8,8`$, and checks all eight single deletions. This explains the role of the other partial transpose. A representative in $`R_{31}`$ has its square in exactly $`R_{44}`$, and the interpolation argument in Section 2 supplies every quotient class.

Counting distinct solutions still fails at multiple intersections. At the origin in the nonreduced example the local relations are $`xy=0`$ and $`x^2=y^2`$. Multiplication gives $`x^3=y^3=0`$, leaving the independent classes $`1,x,y,x^2`$. Four reduced points plus this length-four point give only five distinct evaluations. The additional coefficient functionals of the test in Section 6 supply the other three dimensions before positivity removes the nilpotent directions.

With a common factor the finite quotient applies only to the residual pair. Dividing by that factor at all residual points would require an unjustified nonvanishing assumption. Instead the positive functional uses **two** factors of $`h`$. For a residual class null in that functional, Cauchy–Schwarz on the balanced form makes $`hU`$ orthogonal to every balanced test, so the functional with **one** factor descends to the same positive support. Only there can the remaining division be performed. Removing the atoms leaves the circle problem of Section 5.

## Context and sources

The discussion after Theorem 2 in arXiv:1203.3711 and the four-qubit search and Appendix A of arXiv:1206.3088 motivate generic separability at (5,7,7). The review arXiv:2506.10185 describes the numerical evidence on extremal ranks. Here the argument covers all states in the specified family, including multiple intersections and common components. I found no earlier Commons solution on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14336) · [arXiv 1203.3711](https://arxiv.org/abs/1203.3711) · [arXiv 1206.3088](https://arxiv.org/abs/1206.3088) · [arXiv 2506.10185](https://arxiv.org/abs/2506.10185)
