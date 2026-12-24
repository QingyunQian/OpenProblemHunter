# Reading off fractal corners from the condensed lattice theory

## Input and scope

Use the infinite periodic lattice (a larger finite cell is allowed) and additive finite-range local charge processes. For prime $`p`$ the data are a matrix


```math
G:R^m\longrightarrow R^a,\qquad R=\mathbb F_p[X_1^{\pm1},\ldots,X_D^{\pm1}].
```


Each column is the charge change of one allowed elementary operation. A monomial translates it. Thus products, repetitions and inverses of local operations give precisely $`\operatorname{im}G`$ as finite changes. One obtains the columns by reducing the **actual** lattice Gauss or charge-change stencils modulo $`p`$, using reversed translations if taking a lattice adjoint. Include all screening processes. If only charges in a specified finitely generated translation module $`E`$ are allowed, use $`E`$ in place of $`R^a`$ with $`\operatorname{im}G\subseteq E`$. This answer concerns charge support. It assumes no additional kinetic constraints on composing the elementary moves. Continuum polynomial shifts alone do not specify the stencil or this image.

Put $`M=E/\operatorname{im}G`$. A finite cluster $`v`$ is nontrivial if its class $`c`$ is nonzero. A scalable corner pattern means well-separated translates of a fixed such cluster with fixed nonzero scalar weights at the dilates of a finite stencil. The operator must be a product of allowed moves. Include at least three noncollinear corners for a planar fractal. The following three tests clarify a distinction that a picture of the corners alone cannot make. Assume $`D\ge2`$ for noncollinear corners.

## From gauged multipole data to the lattice module

Here is the explicit dictionary when the inputs are given as the invariant derivatives of a gauged polynomial shift, rather than as a list of charge moves. Write $`\theta_b(x)`$ for independent local gauge parameters on the matter species in a cell. Replace each invariant derivative in the gauge variation of the gauge potentials by its specified finite-difference stencil, including all length factors and lattice offsets **before** condensation. Use the primitive compact normalization, in which the variation reads

```math
\delta a_\alpha(x)=\sum_{b,u}d_{\alpha b}(u)\theta_b(x+u),
 \qquad d_{\alpha b}(u)\in\mathbb Z .
```

The phase acquired by $`\exp(i a_\alpha(x))`$ is the exponential of this variation. Thus its charge at $`x+u`$ is $`d_{\alpha b}(u)`$ up to an overall sign convention. Equivalently insert this variation in the Gauss generator $`\sum_{\alpha,x}E_\alpha(x)\delta a_\alpha(x)`$ and collect the coefficient of each independent $`\theta_b(y)`$. It is $`\sum_{\alpha,u}d_{\alpha b}(u)E_\alpha(y-u)`$. Raising $`E_\alpha(x)`$ by one gives precisely that charge column. In the convention encoding a charge at $`y`$ by $`X^y`$ one therefore has

```math
G_{b\alpha}(X)=\sum_u d_{\alpha b}(u) X^u \pmod p .
```

This is the adjoint of the parameter-to-field difference map in configuration space. No second reversal of powers is needed with the displayed definition of $`u`$. Multiplication of compact operators adds the columns. A charge-$`p`$ condensate adds $`p`$ times each screened generator before passage to the quotient. If the microscopic compact variables admit only a specified sublattice of shifts, first compose with its generating matrix, and append any other allowed local screening columns. This derives the input to the tests from the effective gauge variations and the specified lattice compactification. A mere continuum Taylor symbol without this information does not fix a prediction at lattice scales.

## Tests

Form the finite list $`\mathcal P`$ of **nonzero associated primes** of $`M`$. Equivalently these are the associated primes of its torsion submodule $`T`$. For each compute the direction lattice


```math
\Lambda_P=\{u\in\mathbb Z^D:X^u-1\in P\}.
```



1. Scalable corners exist iff $`\mathcal P`$ is nonempty. This is Haah's fractal-generator criterion (Definition 10 and following discussion in arXiv:1204.1063), including strings. The scale recursion below is also Haah's construction. The contribution here is the string separation in tests 2 and 3.
2. Scalable corners exist for a charge which cannot itself be translated by any finite string step iff $`\mathcal P\ne\varnothing`$ and $`\bigcap_{P\in\mathcal P}\Lambda_P=\{0\}`$.
3. Scalable corners exist for a charge not annihilated even by a product of finitely many nontrivial string differences iff **some** $`P\in\mathcal P`$ has $`\Lambda_P=\{0\}`$. This stronger test rules out every sum of finitely many individually mobile charges. It does not equate arbitrary product torsion with a direct sum of string modules.

A string step means producing a cluster and its opposite translated by $`u\ne0`$. Concatenation then transports it arbitrarily far in a bounded-width corridor. Allowing a nonzero relative scalar does not affect existence since the multiplicative group of the field is finite. A prescribed species can be tested by applying the annihilator conditions directly to its cyclic module.

## Proof and operator

One finite pattern already gives $`Fc=0`$ for a nonzero Laurent polynomial $`F`$. Conversely for such a relation solve $`G h=Fv`$ once. Then


```math
G(F^{p^j-1}h)=F(X_1^{p^j},\ldots,X_D^{p^j})v,\qquad
F^{p^j-1}=\prod_{k=0}^{j-1}F(X^{p^k})^{p-1}.
```


This is a local-process recursion by translated copies at successive scales, including any cancellations modulo $`p`$. Distinct corners separate because $`v`$ has finite support. A monomial cannot annihilate $`c`$. If the support of $`F`$ lies on a line, it is a monomial times a univariate polynomial in a primitive direction with nonzero constant term. This polynomial divides $`t^n-1`$ for some $`n`$ since multiplication by $`t`$ is a unit in a finite quotient ring. Such a charge already admits strings. Conversely a string relation can be multiplied by a transverse difference to make noncollinear corners, which explains the weakness of the inclusive test. In tests 2 and 3 every annihilator stencil is automatically noncollinear. These statements concern the specified corner action, independent of dressing an operator by neutral moves.

For completeness $`R`$ is Noetherian and $`M`$ finite as an $`R`$-module in the sense of finite generation. Its nonzero associated primes come from elements killed by nonzero polynomials, exactly those in $`T`$. A nonzero finite module has an associated prime. This proves test 1. Use also the elementary support identity


```math
\sqrt{\operatorname{Ann} T}=\bigcap_{P\in\mathcal P}P .
```


For example a primary decomposition of zero in $`T`$ gives this equality by taking the radicals of the component annihilators.

A common nonzero direction puts $`X^u-1`$ in the radical. Some power therefore kills all of $`T`$, and increasing the power to $`p^j`$ gives a single string difference. In the other direction choose $`c_P`$ with annihilator exactly $`P`$. The copies $`R c_P\simeq R/P`$ inside $`T`$ form a direct sum. Indeed if a new copy intersected a preceding direct sum nontrivially, a nonzero element of that intersection would have annihilator the new prime on one side and an intersection of earlier primes on the other. A finite intersection equal to a prime must equal one of its factors, by taking their product. Hence $`\sum c_P`$ has annihilator $`\bigcap P`$ and has no string step when the common lattice is trivial. This proves test 2.

For test 3 take $`c_P`$ for the indicated prime and use primality. Conversely if every prime contains a string difference, the product of one such difference per prime lies in the radical above, so a power of that product kills all torsion. A sum of mobile species is killed by the product of their differences.

All tests involve finite algebra. For example after primary decomposition, on a normal projective model of the function field of $`R/P`$ take the divisor vectors of the finitely many coordinate functions. One may normalize the projective closure. Only the union of their finitely many divisor supports is needed. The integer kernel of this divisor matrix gives the directions where the monomial is constant, because a rational function with no poles on this normal projective variety is constant over its finite constant field. These constants are roots of unity. Thus the kernel has the same rational span as $`\Lambda_P`$ and rational intersections suffice for the zero tests (clear denominators and common finite orders). No enumeration of unbounded patterns is involved.

## Applying both separation tests to the posing paper

Take the degenerate $`(1,1)`$ case of Gromov, arXiv:1812.05104, Eqs. (61), (64)–(65), Fig. 6 and Eqs. (108)–(110). In unit lattice normalization write $`D=\partial_x+\partial_y`$. The invariant derivatives are $`D,\partial_xD,\partial_yD`$. The forward differences in the charge-column convention above give $`L=X+Y-2`$, $`(X-1)L`$, $`(Y-1)L`$. Reducing all three at charge-three condensation gives

```math
H_1=1+X+Y,\quad
 H_2=X^2+XY+2Y+2,\quad
 H_3=Y^2+XY+2X+2.
```

These agree with the paper's displayed charge patterns. The second and third are multiples of the first and $`H_1^2=H_2+H_3`$ in characteristic three. Hence the **full** image ideal is $`(1+X+Y)`$. For the charge sector of this realization

```math
M=\mathbb F_3[X^{\pm1},Y^{\pm1}]/(1+X+Y)
 \simeq\mathbb F_3[X,X^{-1},(1+X)^{-1}] .
```

This is a domain, with the only associated prime $`(1+X+Y)`$ in the original ring. For $`X^iY^j=1`$, substitution gives $`X^i(-1-X)^j=1`$. Orders at $`0`$ and $`-1`$ give $`i=j=0`$. Both tests 2 and 3 pass. No product of nontrivial translation differences kills the unit class. As a check, acting with the first field with coefficients $`H_1^{3^k-1}`$ leaves charges precisely at $`(0,0),(3^k,0),(0,3^k)`$. There are $`6^k`$ occupied process sites since each ternary digit selects one of the six nonzero terms of $`H_1^2`$ without a carry. By contrast reducing the same integer stencils at two gives the image $`(X+Y)`$, containing $`XY^{-1}-1`$. Here test 1 alone holds. This comparison uses the same compact normalization throughout.

## Examples and modulus

For $`G=[1+X+Y]`$ the quotient embeds in $`\mathbb F_p(X)`$ via $`Y=-1-X`$. The valuations at $`0,-1`$ force both exponents of any constant monomial to vanish. Test 3 holds. At $`p=2`$ the process uses the Sierpinski triangle. In contrast $`R/(X-1)\oplus R/(Y-1)`$ in two dimensions passes test 2 but fails test 3. Each string constituent moves and the composite has no common direction. A free charge module passes none.

If the condensate modulus is composite, decompose into prime powers by the Chinese remainder theorem. For a prime-power component of exponent $`\ell^e`$ use its submodule killed by $`\ell`$ as an $`\mathbb F_\ell`$ Laurent module, **not** the quotient obtained by naively reducing the presentation. This gives the same existence tests within that component for stencils with a unit coefficient. Indeed a nonzero charge killed by such a stencil generates a cyclic module whose associated primes contain $`\ell`$ and have nonzero reduction since they contain the stencil. Their witnesses are killed by $`\ell`$. The radical and direct-sum arguments apply there too, since a sufficiently high power of $`X^u-1`$ killing the module implies a single difference kills it. To see this last assertion put $`z=X^u-1`$ with $`z^k=0`$ on the module. In $`(1+z)^{\ell^j}`$ all coefficients for $`1\le i<k`$ vanish modulo $`\ell^e`$ for large $`j`$ by $`i\binom{\ell^j}{i}=\ell^j\binom{\ell^j-1}{i-1}`$. Conversely any witness killed by $`\ell`$ uses the field recursion above by lifting its relation and working on its charge class. For an existence question allowing a single prime species it suffices that one component pass. This last extension does not require simultaneous dilation of prescribed species at different primes.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
