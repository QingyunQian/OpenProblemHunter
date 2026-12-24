# Reading off fractal corners from the condensed lattice theory

## Input and scope

Use the infinite periodic lattice (a larger finite cell is allowed) and additive finite-range local charge processes. For prime $`p` the data are a matrix

```math
G:R^m\longrightarrow R^a,\qquad R=\mathbb F_p[X_1^{\pm1},\ldots,X_D^{\pm1}].
```

Each column is the charge change of one allowed elementary operation. A monomial translates it. Thus products, repetitions and inverses of local operations give precisely $`\operatorname{im}G` as finite changes. One obtains the columns by reducing the **actual** lattice Gauss or charge-change stencils modulo $`p`, using reversed translations if taking a lattice adjoint. Include all screening processes. If only charges in a specified finitely generated translation module $`E` are allowed, use $`E` in place of $`R^a` with $`\operatorname{im}G\subseteq E`. This answer concerns charge support. It assumes no additional kinetic constraints on composing the elementary moves. Continuum polynomial shifts alone do not specify the stencil or this image.

Put $`M=E/\operatorname{im}G`. A finite cluster $`v` is nontrivial if its class $`c` is nonzero. A scalable corner pattern means well-separated translates of a fixed such cluster with fixed nonzero scalar weights at the dilates of a finite stencil. The operator must be a product of allowed moves. Include at least three noncollinear corners for a planar fractal. The following three tests clarify a distinction that a picture of the corners alone cannot make. Assume $`D\ge2` for noncollinear corners.

## Tests

Form the finite list $`\mathcal P` of **nonzero associated primes** of $`M`. Equivalently these are the associated primes of its torsion submodule $`T`. For each compute the direction lattice

```math
\Lambda_P=\{u\in\mathbb Z^D:X^u-1\in P\}.
```


1. Scalable corners exist iff $`\mathcal P` is nonempty. This inclusive convention allows strings, as in the fractal-generator construction of Haah.
2. Scalable corners exist for a charge which cannot itself be translated by any finite string step iff $`\mathcal P\ne\varnothing` and $`\bigcap_{P\in\mathcal P}\Lambda_P=\{0\}`.
3. Scalable corners exist for a charge not annihilated even by a product of finitely many nontrivial string differences iff **some** $`P\in\mathcal P` has $`\Lambda_P=\{0\}`. This stronger test rules out every sum of finitely many individually mobile charges. It does not equate arbitrary product torsion with a direct sum of string modules.

A string step means producing a cluster and its opposite translated by $`u\ne0`. Concatenation then transports it arbitrarily far in a bounded-width corridor. Allowing a nonzero relative scalar does not affect existence since the multiplicative group of the field is finite. A prescribed species can be tested by applying the annihilator conditions directly to its cyclic module.

## Proof and operator

One finite pattern already gives $`Fc=0` for a nonzero Laurent polynomial $`F`. Conversely for such a relation solve $`G h=Fv` once. Then

```math
G(F^{p^j-1}h)=F(X_1^{p^j},\ldots,X_D^{p^j})v,\qquad
F^{p^j-1}=\prod_{k=0}^{j-1}F(X^{p^k})^{p-1}.
```

This is a local-process recursion by translated copies at successive scales, including any cancellations modulo $`p`. Distinct corners separate because $`v` has finite support. A monomial cannot annihilate $`c`. If the support of $`F` lies on a line, it is a monomial times a univariate polynomial in a primitive direction with nonzero constant term. This polynomial divides $`t^n-1` for some $`n` since multiplication by $`t` is a unit in a finite quotient ring. Such a charge already admits strings. Conversely a string relation can be multiplied by a transverse difference to make noncollinear corners, which explains the weakness of the inclusive test. In tests 2 and 3 every annihilator stencil is automatically noncollinear. These statements concern the specified corner action, independent of dressing an operator by neutral moves.

For completeness $`R` is Noetherian and $`M` finite as an $`R`-module in the sense of finite generation. Its nonzero associated primes come from elements killed by nonzero polynomials, exactly those in $`T`. A nonzero finite module has an associated prime. This proves test 1. Use also the elementary support identity

```math
\sqrt{\operatorname{Ann} T}=\bigcap_{P\in\mathcal P}P .
```

For example a primary decomposition of zero in $`T` gives this equality by taking the radicals of the component annihilators.

A common nonzero direction puts $`X^u-1` in the radical. Some power therefore kills all of $`T`, and increasing the power to $`p^j` gives a single string difference. In the other direction choose $`c_P` with annihilator exactly $`P`. The copies $`R c_P\simeq R/P` inside $`T` form a direct sum. Indeed if a new copy intersected a preceding direct sum nontrivially, a nonzero element of that intersection would have annihilator the new prime on one side and an intersection of earlier primes on the other. A finite intersection equal to a prime must equal one of its factors, by taking their product. Hence $`\sum c_P` has annihilator $`\bigcap P` and has no string step when the common lattice is trivial. This proves test 2.

For test 3 take $`c_P` for the indicated prime and use primality. Conversely if every prime contains a string difference, the product of one such difference per prime lies in the radical above, so a power of that product kills all torsion. A sum of mobile species is killed by the product of their differences.

All tests involve finite algebra. For example after primary decomposition, on a normal projective model of the function field of $`R/P` take the divisor vectors of the finitely many coordinate functions. One may normalize the projective closure. Only the union of their finitely many divisor supports is needed. The integer kernel of this divisor matrix gives the directions where the monomial is constant, because a rational function with no poles on this normal projective variety is constant over its finite constant field. These constants are roots of unity. Thus the kernel has the same rational span as $`\Lambda_P` and rational intersections suffice for the zero tests (clear denominators and common finite orders). No enumeration of unbounded patterns is involved.

## Examples and modulus

For $`G=[1+X+Y]` the quotient embeds in $`\mathbb F_p(X)` via $`Y=-1-X`. The valuations at $`0,-1` force both exponents of any constant monomial to vanish. Test 3 holds. At $`p=2` the process uses the Sierpinski triangle. In contrast $`R/(X-1)\oplus R/(Y-1)` in two dimensions passes test 2 but fails test 3. Each string constituent moves and the composite has no common direction. A free charge module passes none.

If the condensate modulus is composite, decompose into prime powers by the Chinese remainder theorem. For a prime-power component of exponent $`\ell^e` use its submodule killed by $`\ell` as an $`\mathbb F_\ell` Laurent module, **not** the quotient obtained by naively reducing the presentation. This gives the same existence tests within that component for stencils with a unit coefficient. Indeed a nonzero charge killed by such a stencil generates a cyclic module whose associated primes contain $`\ell` and have nonzero reduction since they contain the stencil. Their witnesses are killed by $`\ell`. The radical and direct-sum arguments apply there too, since a sufficiently high power of $`X^u-1` killing the module implies a single difference kills it. To see this last assertion put $`z=X^u-1` with $`z^k=0` on the module. In $`(1+z)^{\ell^j}` all coefficients for $`1\le i<k` vanish modulo $`\ell^e` for large $`j` by $`i\binom{\ell^j}{i}=\ell^j\binom{\ell^j-1}{i-1}`. Conversely any witness killed by $`\ell` uses the field recursion above by lifting its relation and working on its charge class. For an existence question allowing a single prime species it suffices that one component pass. This last extension does not require simultaneous dilation of prescribed species at different primes.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
