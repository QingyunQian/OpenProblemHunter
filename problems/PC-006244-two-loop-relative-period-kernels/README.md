# PC-6244 | A common generating system from ordinary relative periods

We give a **redundant** answer to the function-space question. Its price is the use of ordinary *relative* period matrices of explicit polynomial complements. Its benefit is that no classification of the pure factors of those matrices, canonical basis conjecture or assumption on the maximal cut of a subsector is needed.

The output is a finite collection of matrices of dimension-independent periods, a finite list of one-forms up to rational multipliers, an explicit rule for the multipliers at every weight in the regulator, and scalar boundary series with no integrations left. Only ordinary one-dimensional iterated integration is needed after the period matrices and boundary data are supplied. This does not purport to give a minimal alphabet or a pure-weight grading.

## 1. A finite list of polynomial pairs

Work first with Euclidean invariants and positive generic masses. Strip Gamma and dimension-scale factors in the usual Gaussian parametrization. For a connected two-loop graph in a primary sector (largest Schwinger coordinate fixed to 1) the twist common to the top forms is

```math
 W^\epsilon=(U^3/F^2)^\epsilon .
```

Here $`U`$ is the spanning-tree polynomial and $`F=U\sum m_i^2\alpha_i+\sum_T p_T^2\prod_{e\notin T}\alpha_e`$ with the second sum over spanning two-forests and Euclidean momentum squares. Indeed the scalar exponents are $`\nu-3D/2`$ and $`D-\nu`$ for total power $`\nu`$. Gaussian moments of polynomial numerators only change integer powers and rational coefficients, since each contraction uses an inverse quadratic matrix and the radial integration shifts by an integer. Positive integral dots contribute numerator monomials. Bridges can be factored out. Include one-loop factors with twist $`U^2/F`$ and take products where needed.

For an explicit finite enumeration, choose tree chords as loop momenta. Each line has loop coefficients in $`\{0,\pm1\}^2`$ and an arbitrary four-vector shift. There are at most eleven nonconstant scalar-product coordinates (three loop products and at most eight loop–external products). For more denominators a linear dependence of the nonconstant parts gives a nonzero constant for generic independent squared masses. Divide by that constant to express 1 as a combination of denominators and iterate to reduce the total positive powers. This works also if there is an earlier dependence. Thus at most eleven different loop denominators are needed. For the reduced lists one can equivalently form $`U,F`$ by completing the square, with $`U=\det\sum\alpha_i c_ic_i^t`$ for loop coefficients $`c_i`$. The Euclidean remainder times $`U`$ is a sum of squared augmented minors by Cauchy–Binet, with nonnegative coefficients. Rank loss giving an empty loop yields zero in dimensional regularization. This enumeration uses no planar embedding. Arbitrary shifts are parameters, with restrictions to lower external rank handled by taking the generic point on that stratum or by continuation.

Subdivide the positive log-coordinate orthant of the remaining $`d\le10`$ parameters into simplicial cones of simultaneous minimum monomials of $`U,F`$, using their finite supports. For integral independent ray generators $`v_i`$ use $`\alpha_j=\prod_i t_i^{v_{ij}}`$, $`0<t_i<1`$, including the absolute determinant Jacobian. This is the [geometric sector construction](https://arxiv.org/abs/1806.01086). On each cube

```math
 U=t^a u,\quad F=t^a f,\quad W=t^a u^3/f^2 .
```

Indeed the fixed primary mass gives a term $`m_*^2U`$ in $`F`$, and every other term of $`F`$ has at least the order of $`U`$ along each nonnegative ray (also immediate by adjoining an edge to a two-forest or expanding an augmented minor). Both $`u,f`$ have positive constant terms and no zeros on the Euclidean cube. A rational integrand can have coordinate poles only at $`t_i=0`$ with $`a_i>0`$. The one-loop rule has the same remaining exponent $`a`$. This equality of orders is why a second regulator is unnecessary here.

## 2. The ordinary periods to use

For **each** cube in the list take the following algebraic pair over the field $`K`$ of rational kinematic parameters:

```math
 X=\mathbb A^d\setminus\{uf\prod_{a_i>0}t_i=0\},\qquad
 B=X\cap\left(\bigcup_i\{t_i=1\}\cup\bigcup_{a_i=0}\{t_i=0\}\right).
```

Use **all degree $`d`$ ordinary relative periods of $`(X,B)`$**, for example integrate a de Rham basis in the alternating complex of $`X`$ and all intersections of the displayed faces over a relative Betti basis. This is a specification by polynomial data independent of dots, regulator order and master choices. It includes lower-dimensional face integrals. Matrices and inverses, or equivalently dual periods, are allowed. At generic momenta the list of supports, ray subdivisions and pairs is finite up to renaming variables. The relative periods here have no regulator and are algebraic-form periods on fixed finite-dimensional spaces.

Here is the reason these particular periods suffice. Write $`R=K[\epsilon]_{(\epsilon)}`$. Compactify the pair by resolving the boundary, keeping the smooth affine pair unchanged, over a smooth open set of parameters. Write $`D_\infty`$ for the removed divisor and use the strict face intersections for the relative complex, resolving the diagram compatibly. Take the logarithmic de Rham complexes on these proper strata with differential

```math
 \nabla=d+\epsilon\,d\log W\wedge
```

and simple logarithmic forms along the removed divisor. On a face restrict $`W`$. Use the alternating relative totalization with the ambient stratum in face degree zero. This is the ordinary logarithmic comparison construction, cf. [Esnault–Viehweg](https://page.mi.fu-berlin.de/esnault/books/esvibuch.pdf). We spell out the regulator issues.

* Each term has finite coherent cohomology over $`R`$ by properness, hence total hypercohomology is finite over $`R`$. Inverting $`\epsilon`$ gives the twisted affine relative cohomology. Locally, allowing higher poles one coordinate at a time adds graded pieces contracted by the normal Euler operator divided by $`\epsilon\,\operatorname{ord}_D W-k`$ at extra pole order $`k>0`$. This is a unit even for zero residue. Equivalently one uses the logarithmic comparison theorem stratum by stratum. At zero twist the same argument gives ordinary relative cohomology.
* The absolute logarithmic differential filtered by base degree gives the Gauss–Manin connection on this finite module **over $`R`$**. Indeed the relative normal crossings model gives the exact sequence modulo two base differentials with kernel base one-forms tensored with the relative complex shifted by one. Its connecting map is the connection, also on the alternating diagram. Flatness follows from the absolute differential squaring to zero. No inversion of $`\epsilon`$ occurs.
* Take degree $`d`$ modulo $`R`$-torsion. The result is free over the discrete valuation ring and stable under that connection, since base derivatives fix $`\epsilon`$. Its specialization is a **subquotient** of the degree $`d`$ ordinary relative system. To see this, multiplication by $`\epsilon`$ on the complex gives an injection of hypercohomology modulo $`\epsilon`$ into the cohomology of the specialized complex. Passing from the module to its free quotient then takes a quotient of this image. These maps respect the connection. This step allows jumps in the dimension of cohomology.

Choose an $`R`$-basis of the free module. The resulting period column $`I`$ satisfies $`dI=A(\epsilon) I`$ with entries rational in kinematics and $`\epsilon`$, regular at zero regulator over $`K`$. This prescription uses finite algebraic operations on complexes, for instance a proper logarithmic model, coherent cohomology and lattice reduction over the DVR. Basis changes back to requested integrals may have poles. At zero regulator a fundamental matrix $`Y`$ for $`A_0`$ is obtained from the above ordinary periods: in horizontal coordinates take a constant basis for the indicated subspace at one nonsingular base point, transport by the ordinary matrix, then project and retain independent columns. Use duals if working on cohomology rather than its period columns. This construction uses only algebraic changes of frame and ordinary periods and their base values.

## 3. Kernels and explicit prescription

Write

```math
 A(\epsilon)-A_0=\frac{\sum_{j=1}^p\epsilon^j N_j}
 {1+\sum_{j=1}^q\epsilon^j d_j}.
```

Use as kernels the entries of $`Y^{-1}N_jY`$, with the following rational prefactors. Set $`b_0=1`$, $`b_k=-\sum_{j=1}^{\min(k,q)}d_j b_{k-j}`$ and $`b_k=0`$ for $`k<0`$. The order-$`s`$ letter matrix is

```math
 K_s=\sum_{j=1}^p b_{s-j}Y^{-1}N_jY .
```

All $`N_j`$ are rational one-forms. This is a finite generator list over the rational function field, with a specified recursion for the actual letters. For $`Z=Y^{-1}I`$,

```math
 Z_m(x)=Z_m(x_*)+\int_{x_*}^x\sum_{s\ge1} K_s Z_{m-s}.
```

The sum terminates at the lower Laurent order. It follows inductively that the answer consists of Chen iterates of these letters. Poles in rational reductions merely increase the order needed. One does not need to infer an uncut connection from a maximal cut, or assume that the curves of adjacent sectors are isogenous.

## 4. Boundary data without a matching ansatz

Use the positive branch at an ordinary algebraic Euclidean point avoiding frame poles. The column pairs the relative cocycles with a regularized cube. At each removed zero face extend a radial interval starting at a small positive cutoff by a circle at the cutoff with coefficient chosen to cancel its initial twisted boundary ($`1/(\exp(2\pi i a_i\epsilon)-1)`$ for the interval oriented outwards and positive circle). Take products of these replacements. The remaining boundaries lie on $`B`$. The units are nonvanishing in a neighborhood of the real cube. For large positive real regulator the small-circle integrals vanish in the shrinking limit for any fixed rational representative, and the relative pairing is ordinary cube and face integration with the alternating Stokes signs. Equivalently the cone chain consists of the cube together with its successive oriented faces, with signs dual to restriction. This proves the meromorphic continuation prescription for the projective integral, independently of its radial Gamma factor. The product circles also exhibit a finite pole bound at zero.

Over $`K(\epsilon)`$ use the affine de Rham representatives on the face diagram. All terms there are global rational forms because the strata are affine. The degree-$`d`$ components are top forms on the respective faces. After expanding polynomial numerators they give monomials $`t^{k+a\epsilon}`$ times powers $`u^\lambda f^\sigma`$ with affine regulator exponents, on the remaining cube. Pick positive $`c_u,c_f`$ so $`|1-u/c_u|,|1-f/c_f|<1`$ uniformly, e.g. the respective maxima. For each term use

```math
 c_u^\lambda c_f^\sigma
 \sum_{n,m\ge0}\frac{(-\lambda)_n(-\sigma)_m}{n!m!}
 \sum_{\beta}[t^\beta](1-u/c_u)^n(1-f/c_f)^m
 \prod_i\frac1{1+k_i+a_i\epsilon+\beta_i}. \tag{1}
```

The bracket extracts a coefficient of the entire polynomial product. The finite inner sum stays grouped. For large positive regulator this is the binomial theorem and monomial integration. On any bounded regulator disk subtract finitely many Taylor terms at each singular face until the remainder is integrable uniformly. The corresponding continued monomial functional, after clearing its finite pole factors, is bounded by a fixed finite differentiability norm on the cube. Indeed the Taylor terms give exactly the displayed linear denominators and the integral remainder is bounded by the next derivative. The indicated polynomial products in that norm decay geometrically times polynomial factors in $`n,m`$, by the strict uniform bounds. Thus (1) also gives normally convergent Laurent data after pole clearing. Standard Gamma series restore the radial normalization. There are no undetermined boundary constants.

Continue the matrices and iterates along the same path in the smooth parameter locus, using the Feynman prescription from the Euclidean branch and changing local frames if necessary. Generic masses and nonsingular target points are understood as in the question. A singular massless specialization can change endpoint orders and is not justified by termwise substitution in (1).

The [two-loop maximal-cut census](https://arxiv.org/abs/2512.13794), [period rotations](https://arxiv.org/abs/2602.04371) and [canonical-system proposal](https://arxiv.org/abs/2611.26679) motivate the question. The larger relative-period system above trades compactness for coverage, including nonplanar sectors and their mixed subtopologies. It gives no claim that the named pure cut geometries alone generate all these periods.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
