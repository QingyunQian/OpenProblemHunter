# Surgery estimation is BQP-hard at level three

**Theorem.** At $`k=3`$ it is BQP-hard, even for a **single zero-framed knot** in the given plat presentation, to distinguish

```math
|Z(L)|>0.8\quad\hbox{from}\quad |Z(L)|<0.2 .
```

In particular an inverse-polynomial additive estimate of the specified complex number suffices. We use a single instance and need no comparison between surgery and Heegaard normalizations.

The [additional construction](slice.md) gives a real nonnegative gap on zero-framed slice knots, and a constant modulus gap for either unit framing on slice knots giving integral homology spheres.

## 1. Color reduction at level three

Use $`1`$ for the tensor unit (spin zero), $`X`$ for spin 1, $`g`$ for spin $`3/2`$, and $`Y`$ for spin $`1/2`$. Put $`\varphi=(1+\sqrt5)/2`$. The dimensions are $`1,\varphi,1,\varphi`$ respectively. The fusion rules include

```math
X^2=1+X,\qquad g^2=1,\qquad Xg=Y.
```

Here juxtaposition denotes fusion. The integer-spin sector is Fibonacci [F]. From $`\theta_j=\exp(2\pi i j(j+1)/5)`$ we get

```math
\theta_g=-i,\qquad \theta_X=e^{4\pi i/5},\qquad
 \theta_Y=e^{3\pi i/10}=\theta_X\theta_g .
```

Thus double braiding between $`X`$ and $`g`$ is the identity by balancing, since $`Xg`$ is simple. Complex conjugating all data gives the same conclusion.

Write $`a_b`$ for the unit-cap matrix element when every strand has color $`b`$, and $`E`$ for the signed exponent sum of the unoriented braid word (count each Artin generator as $`+1`$). We have

```math
a_1=1,\qquad a_g=R^E,\qquad a_Y=a_X a_g,\qquad R^2=-1. \tag{1}
```

Indeed the invertible color has a one-dimensional fusion space, each elementary crossing acting by $`R=R^{gg}_1`$ with $`R^2=1/\theta_g^2`$. For the product formula, group the $`X`$ and $`g`$ factors in $`(Xg)^{2n}`$ by the unitary shuffle that braids each intervening $`g`$ past the next $`X`$'s. It intertwines an adjacent crossing with the two same-color crossings. To check this, expand the crossing of two blocks by the hexagon identities. Moving the mixed crossings to the shuffles at the two ends cancels the residual double crossing since $`c_{X,g}c_{g,X}=1`$. Equivalently tensoring the two centralizing subcategories gives a braided tensor functor, with tensor constraint the mixed crossing. The regrouped vacuum space is the $`X`$ vacuum space tensored with the $`g`$ vacuum line, since $`g^{2n}=1`$. Each unit cap goes to the product unit cap up to phase by uniqueness of the vacuum channel for a pair. These phases cancel in the matrix element. This proves (1).

If the plat is one knot with $`n`$ cap pairs and $`E`$ divisible by four, the **actual normalization in the question** now gives

```math
\Lambda=2+2\varphi^{n+1},\qquad
 Z=\frac{1+\varphi^{n+1}a_X}{1+\varphi^{n+1}},\qquad
 \big||Z|-|a_X|\big|\le \frac{2}{1+\varphi^{n+1}} . \tag{2}
```

In particular the two large weights add with the same phase. This is why selecting the permutation and the framing will matter.

## 2. Creating the amplitude

Start with any BQP language, amplified to YES probability at least $`0.99`$ and NO probability at most $`0.01`$. For its circuit $`U`$, append a flag initially zero, flip the flag on rejection and apply $`U^\dagger`$ to the computational registers. The all-zero to all-zero matrix element is exactly the original acceptance probability $`p`$, by insertion of the acceptance projector. Allow polynomial overhead for coherent amplification and for nearest-neighbor one- and two-qubit gates.

Use four $`X`$ anyons of total charge 1 per qubit, with the vacuum pairs as $`|0\rangle`$. The space is two-dimensional by the fusion rule. Two such consecutive groups in the total vacuum sector of eight anyons contain the tensor product of the two qubit spaces isometrically, by cutting along the two vacuum boundaries. A two-qubit gate extends by identity on its orthogonal complement. Use the same encoding for ancillas. Add a spectator vacuum pair so $`n=2m+1`$ is odd for $`m`$ encoded qubits, padding with idle qubits to have $`n\ge11`$.

We use projective density for the four- and eight-strand vacuum sectors of Fibonacci theory [FLW, Theorem 6.2 for genus zero]. To spell out the passage from surfaces to braids, cap the outer boundary of a disk by a vacuum disk. A mapping class of the resulting punctured sphere is represented by a braid on the punctures: an extra unmarked disk may be fixed by isotopy, then use the punctured disk braid group. Boundary rotations at the labeled punctures contribute only scalars. Pure braid images are projectively dense as well since they have finite index in the braid image and the projective unitary group is connected. These are fixed-dimensional spaces with a fixed algebraic gate set (see also [F] and [AA]). Solovay–Kitaev therefore compiles with classical cost polynomial in the logarithm of the inverse error. One can use determinant-normalized generators in $`SU`$ since a closed subgroup projecting onto $`PU`$ has full Lie algebra here. For pure braids use a fixed finite generating set and inverses.

For a circuit with $`s\ge1`$ gates use error at most $`1/(100s)`$ per gate on the full local vacuum sector, up to one scalar. For the ideal intermediate states the local charge is always vacuum. Telescoping with actual unitary suffixes and ideal prefixes bounds the final vector error by $`1/100`$ up to a phase, even if the actual braid leaks from the encoding. In particular

```math
\big||a_X|-p\big|\le 1/100. \tag{3}
```

All braids act on polynomially many strands with polynomial length.

## 3. Making the closure a knot

We use the permutation correction idea of Kuperberg [K, p. 206], here solely at the cap end, so no control of different total charge sectors is necessary.

For the current braid label each input cap by its component in the plat closure. If there is more than one component, two neighboring caps have different labels. Insert a braid at the input on their four consecutive strands whose permutation is the middle transposition. This switches the two partner connections on distinct cycles and joins them to a single cycle: cut the two cap edges on different circles and reconnect across them. All other components are unchanged.

Implement this insertion by the middle crossing and a pure braid approximating its projective inverse on the four-strand vacuum space, to error $`1/(100n)`$. This takes polynomial time by the preceding density statement. On the **original cap vector** the four strands have total vacuum. Each new insertion is immediately next to that vector, so it changes the modulus of the present cap matrix element by at most $`1/(100n)`$ by unitarity of the entire previous braid. After at most $`n-1`$ insertions the plat is a knot, $`n`$ is unchanged, and the total extra error is at most $`1/100`$.

## 4. Framing and the final gap

Orient the knot and let $`w`$ be its diagram writhe. At a cap insert positive or negative crossings between the two incident strands to set $`w=0`$. These are individual curls: the strands are oppositely directed there, so each changes the oriented writhe by one in the chosen direction. They do not change the component count or $`n`$, and act by a scalar of unit modulus on the input $`X`$ pair. The number needed is bounded by the current word length.

We verify that the resulting exponent sum is divisible by four. In any oriented knot plat split the strands into the $`n`$ running down and the $`n`$ running up. Each cap at either end contains one of each. In $`E+w`$ crossings between oppositely directed strands cancel, and those between equally directed strands count twice with their braid sign. Modulo two the number of equally directed crossings equals the sum of inversion parities of the two bijections from ordered top cap indices to ordered bottom cap indices, one for each direction. Traversing the knot composes one bijection with the inverse of the other to give a single $`n`$-cycle. The sum of the parities is therefore $`n-1`$ modulo two. Hence

```math
E+w\equiv 2(n-1)\pmod 4.
```

Since $`n`$ is odd and $`w=0`$, the exponent condition in (2) holds. This parity check lets us impose zero blackboard framing while also controlling the unit-cap phases.

Combining (2)–(3) with the insertion bound gives

```math
\big||Z|-p\big|
 \le 2/100+\frac{2}{1+\varphi^{n+1}}<0.04 \qquad(n\ge 11).
```

The claimed gaps follow. Reading the modulus of a complex estimate with additive error below $`0.2`$ and thresholding at $`1/2`$ suffices. All preparation is deterministic classical polynomial time for the uniform circuit family. This proves BQP-hardness in the surgery-specific model as posed.

## References

* [FLW] M. Freedman, M. Larsen and Z. Wang, [The two-eigenvalue problem and density of Jones representation of braid groups](https://arxiv.org/abs/math/0103200), Section 6, Theorem 6.2.
* [F] L. Hormozi, G. Zikos, N. Bonesteel and S. Simon, [Topological Quantum Compiling](https://arxiv.org/abs/quant-ph/0610111), SU(2) at level three and the spin-1 Fibonacci sector. For the twists see [Sullivan, Iadecola and Williamson](https://arxiv.org/abs/2010.15127), Appendix C, SU(2) anyon layers.
* [K] G. Kuperberg, [How Hard Is It to Approximate the Jones Polynomial?](https://theoryofcomputing.org/articles/v011a006/v011a006.pdf), p. 206, pure-braid permutation correction.
* [AA] D. Aharonov and I. Arad, [The BQP-hardness of approximating the Jones Polynomial](https://arxiv.org/abs/quant-ph/0605181), local compilation and plat encoding.
* [Alagic et al.](https://arxiv.org/abs/1003.0923) and [Garnerone et al.](https://arxiv.org/abs/quant-ph/0703037), for the distinction between input models. The cap-weighted estimator used in the proof is the one defined in PC-6282.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
