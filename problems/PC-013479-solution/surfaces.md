# A surface and monodromy test at the shortest links

For **nondegenerate** forms in PC-13479 one can dispense with the four-dimensional gauge equations of the [general criterion](proof.md). Here is a test using surfaces in the three-manifold, the way their ends go around the shortest orbits, and the ordinary double cover $`S^3\to\mathbb{RP}^3`$. In an important case one needs only the existence of a single surface. There are no prescribed interior points, no counts through such points and no differential to compute. The surface step remains an elliptic problem.

## 1. Instructions

Let $`Y=\mathbb{RP}^3`$, $`R`$ the Reeb field, $`\xi=\ker\lambda`$, $`\pi=1-R\otimes\lambda`$ the projection onto $`\xi`$. Use the global symplectic framing and the list of minimizing links from Section 3 of the general criterion. In particular minimize over **all** nonempty class-zero sets before dropping hyperbolic repetitions. Retain only the links $`K`$ for which

```math
Q+\sum_i\sum_{j=1}^{m_i}\operatorname{CZ}(\gamma_i^j)=2,
 \qquad Q=\operatorname{lk}(K,K')
\tag{1}
```

with $`K'`$ the framed push. Each link is either a simple contractible orbit, two distinct noncontractible orbits or a double noncontractible elliptic orbit.

Make a list of ends $`\eta_1,\ldots,\eta_e`$. For simple entries take one ordinary end each. For a double elliptic entry with rotation number $`\theta`$ take two simple ends if $`\{\theta\}<1/2`$, one doubly covering end if $`\{\theta\}>1/2`$. Here braces denote the fractional part. Put

```math
g=\frac{4-e-\sum_{a=1}^e\operatorname{CZ}(\eta_a)}{2}.
\tag{2}
```

Discard the link unless $`g`$ is a nonnegative integer.

Choose a generic smooth complex structure $`J`$ on the oriented two-plane field compatible with $`d\lambda|_\xi`$. Use connected genus $`g`$ surfaces with $`e`$ punctures, varying the conformal structure $`j`$. Solve for a map $`v`$ into $`Y`$ satisfying

```math
\pi\,dv\circ j=J\pi\,dv,\qquad
 v^*\lambda\circ j\ \text{is exact}.
\tag{3}
```

Write $`dh=v^*\lambda\circ j`$. At each puncture in conformal coordinates $`(s,t)\in [s_0,\infty)\times\mathbb R/\mathbb Z`$, $`j\partial_s=\partial_t`$, require $`v(s,t)`$ to approach the specified oriented end of period $`T`$ at time $`Tt`$ up to a constant phase, and $`h-Ts`$ to approach a constant, with exponential convergence including derivatives. The ends may be matched in any order. Identify solutions by conformal reparametrization, including interchange of identical ends. Do not mark asymptotic rays. The primitive has no chosen additive constant.

**Short version.** If $`g=0`$ and all the end indices in (2) are odd, assign the bit one to $`K`$ exactly when (3) has a solution. One surface suffices.

**General version.** The solution space is a finite disjoint union of circles, possibly empty. For each circle do the following.

1. Carry the domains around it, keeping the end angles as boundary circles, to obtain a compact three-manifold $`W`$ fibered over the circle. Its boundary is a union of tori. On each torus the limiting map goes to the corresponding simple orbit. Record the homomorphism $`\ell:H_1(\text{torus};\mathbb Z)\to\mathbb Z`$ giving turns around this orbit. Its value on the end circle is the positive covering number, up to orientation. This description also works if going around the family interchanges two ends.
2. Fill that torus by a solid torus whose meridian is the **primitive** slope in $`\ker\ell`$. Do this at every boundary torus, obtaining a closed $`M`$. For loops in $`W`$ record whether their images under $`v`$ lift closed to $`S^3`$, assigning zero for closed and one otherwise. These data give a unique $`x\in H^1(M;\mathbb F_2)`$ by the meridian rule.
3. Compute the bit

```math
d_W=\langle x\smile x\smile x,[M]_2\rangle.
\tag{4}
```

For instance on an ordered triangulation with a cocycle representing $`x`$, sum $`x_{01}x_{12}x_{23}`$ over the ordered tetrahedra modulo two. Add the bits for the circles belonging to this **one** link modulo two.

**Criterion.** Equality holds if and only if at least one retained link has bit one. Do not add the bits of different links. The short version and the general version agree when both apply. The general gauge criterion and its limiting rule remain available for arbitrary degenerate forms.

## 2. Why the families are circles

We give the proof using Fredholm and intersection results in [Hutchings' lecture notes](https://arxiv.org/pdf/1303.5789), especially Proposition 3.7, Sections 3.9–3.10, Lemma 5.5 and Lemma 5.12. Extend $`J`$ to the symplectization by sending the coordinate vector in the real direction to $`R`$. Then (3) with its global period condition says exactly that $`(h,v)`$ is holomorphic. This follows by splitting the equation into the two real coordinates along $`\partial_h,R`$ and the contact plane. For instance $`dh\circ j=-v^*\lambda`$. The stated asymptotics give finite energy by Stokes, and conversely the nondegenerate end theorem gives these asymptotics for finite-energy curves with the indicated positive ends. Translation of the first coordinate disappears by forgetting the constant of integration.

Consider all holomorphic currents with positive ends $`K`$ and no negative ends. Each nonconstant component has positive ends whose total homology is zero. No proper nonempty subcollection of $`K`$ has this property, by minimality of its action. Thus the current is connected with weight one. A nontrivial cover is also impossible by applying the same argument to its underlying curve. There are no trivial cylinders. Since $`H_2(Y;\mathbb Z)=0`$, the relative class is unique. By (1) its ECH index is two. Proposition 3.7 makes it embedded with Fredholm index two for generic $`J`$. The positive partition condition gives exactly the indicated list of ends. For multiplicity two this follows directly from the outgoing lattice path from $`(0,0)`$ to $`(2,\lfloor2\theta\rfloor)`$ after subtracting the integer slope. The Chern term vanishes in the global framing. The Fredholm index formula $`2=-\chi+\sum_a\operatorname{CZ}(\eta_a)`$ gives (2).

Thus all the curves just considered are included in (3), and conversely. The embedded curves have no residual domain automorphisms. Regularity gives smooth two-dimensional local moduli before translation, with the free translation direction removed in (3). This yields a smooth one-manifold without boundary. The real translation can be fixed locally by a transverse slice. For a global normalization one may set $`\int h\,v^*d\lambda=0`$, using exponential end decay and $`\int v^*d\lambda=\mathcal A(K)>0`$.

There is no possible broken limit with two nontrivial levels in Lemma 5.12. An intermediate set would be nonempty of class zero and action strictly less than the minimum. For precision about families of *domains*, apply also [Bourgeois–Eliashberg–Hofer–Wysocki–Zehnder, Theorem 10.1](https://arxiv.org/pdf/math/0308183) with the fixed genus, punctures and bounded energy. In any limiting building the sum of the actions at every slice between levels is a zero-class action. Hence only one level can carry positive $`d\lambda`$-area. All higher levels have only covers of trivial cylinders, preserving each orbit's total multiplicity. The positive-area level has no negative ends, with the same total positive data $`K`$. Its nonconstant part on the normalization is the single embedded curve just analyzed, with **the same genus and the same number and multiplicities of punctures**.

In particular there is no hidden degeneration of the domains. Smoothing a node between two points of that curve would add genus. More generally the arithmetic genus is the sum of component genera plus the cycle rank of the glued graph, so all remaining components have genus zero and the graph is a tree. Each nonconstant connector over a trivial cylinder has at least two punctures and thus Euler characteristic at most zero. Unmarked constant components are stable only with at least three special points. Equivalently, add the Euler characteristics of all punctured components, counting the branches of nodes as extra punctures. This must equal the original punctured Euler characteristic, since the gluing circles have characteristic zero. The main component already accounts for it before any extra nodal punctures. Thus there are no nodes, ghosts or branched connectors with three or more ends. Two-ended covers of a trivial cylinder are unbranched away from the ends and add no moduli after removing redundant levels. This proves compactness in the ordinary unbroken moduli. It proves in particular finiteness of the circle list.

Local charts carry the family of domains by the implicit function theorem for regular embedded curves. One can truncate at a common large regular height of the normalized $`h`$. In local cylindrical end coordinates the height derivative is bounded below there, and the loops are uniformly close to the limiting orbits, by the end asymptotics on the local charts and compactness. The truncated surfaces form a bundle. Attach collars taking the boundary maps to the cores by tubular retraction. This is equivalent to retaining the limiting end angles for the purposes of the winding data and (4). The tori occur because return maps preserve the boundary orientations, even if one must pass around the base more than once to return to a particular end.

## 3. Why the cube is the required bit

A map from a torus to a circle extends to a solid torus if and only if it kills the meridian on first homology. This follows by identifying circle-valued homotopy classes with integral degree-one cohomology, then using a collar to realize the original boundary map. Thus projection of the family extends over the fillings to $`F:M\to Y`$, taking each solid torus into its orbit. In the truncated version the attached collars map into arbitrarily small tubes. The homomorphism $`H_1(W)\to H_1(M)`$ is onto with precisely the filled slopes imposed as relations. This proves the assertion about $`x`$. It is $`F^*u`$ for the generator $`u\in H^1(\mathbb{RP}^3;\mathbb F_2)`$. The cohomology ring of projective space gives $`\langle u^3,[Y]_2\rangle=1`$. Consequently (4) equals the mod-two degree of $`F`$, regardless of all filling choices.

To verify the criterion, choose a common generic point of $`Y`$ off the limiting knots and away from the small collars and fillings. The degree is the parity of inverse images in the interior of the surface bundle. Each inverse image gives a unique translate of the lifted surface through the given point at height zero. Conversely every such curve gives an inverse image. There is no overcount from ends, markings or multiple points, since the lifted curves are embedded, and two preimages at different heights give different translates. This identifies the sum for $`K`$ with the empty-set coefficient of the ECH point operation on $`K`$. It explains the use of the cube, but the test itself only checks the topology of the families and the lifting of loops.

For a window just above the minimum, the nonempty class-zero generators all have the minimum action. Their differential can have only the empty generator as output, and that coefficient must vanish since the empty class is nonzero in full homology. They are therefore cycles. The point operation on each has only the empty generator as a possible output by strict action decrease. Only the links in (1) have the requisite grading. Thus a linear combination can give the empty class precisely if a single link has odd bit. Conversely that link itself gives the class in the required window. Local finiteness of action and the lower bound $`c_1\ge A^0_{\min}`$ finish the equivalence. This proof of correctness does not require the gauge test.

## 4. Why a single surface suffices in the short version

Consider two distinct lifted curves with this same $`K`$, allowing arbitrary real translations, including two different translates of the same curve. The two have no common component. Their intersection number in the interior is

```math
Q+\sum_{\gamma}\ell_\tau(\zeta_\gamma,\zeta'_\gamma)
\tag{5}
```

by [Hutchings, Definition 2.12](https://arxiv.org/pdf/0805.1240), where the braids at each positive knot are taken at large height. The sign is plus since the relative pairing subtracts the positive end linking from the interior intersection count. The distinct ends are disjoint sufficiently high. For an end of covering number $`a`$ and another of number $`b`$ at the same simple orbit $`\gamma`$, the linking contribution is at most

```math
\max\{b\lfloor\operatorname{CZ}(\gamma^a)/2\rfloor,
       a\lfloor\operatorname{CZ}(\gamma^b)/2\rfloor\}
```

by Lemma 5.5 of the lecture notes applied to the union. The estimate includes the case of asymptotic leading terms that agree.

When all ends are simple with pairwise distinct underlying knots, genus zero gives $`\sum\operatorname{CZ}(\eta_i)=4-e`$. Since all end indices are odd, (5) is at most

```math
2-(4-e)+\tfrac12(4-e-e)=0.
```

For a single doubly covering end of an elliptic orbit, (2) gives $`\operatorname{CZ}(\gamma^2)=3`$. The elliptic rotation in the chosen framing then lies in $`(1/2,1)`$, so $`\operatorname{CZ}(\gamma)=1`$. The bound is $`2-1-3+2=0`$. For two simple ends at that same orbit (2) would give $`\operatorname{CZ}(\gamma)=1`$, and all four pairwise linking bounds are zero. Here $`Q=1-\operatorname{CZ}(\gamma^2)\le0`$ as well. Thus all distinct lifts are disjoint by positivity of intersections.

This has a strong consequence. The projection from the union of the **interiors** of the domain bundles to $`Y`$ is injective. Two different points with the same projection could be aligned in height, producing an intersection of distinct lifts or contradicting embeddedness within one lift. No curve is invariant by a nonzero real translation because its height is bounded below. By invariance of domain the image is open. Away from the knots it is also relatively closed by compactness with the end circles added. If a surface exists, this image meets the knot complement and hence contains all of it by connectedness. Every point of that complement consequently has a unique preimage. For a regular point this gives total degree one modulo two, proving the short test.

## 5. Consequences readable from the ends

Here are some direct checks of the topology in (4).

* For a single ordinary disk end the domain bundle is a solid torus. The end circle is a meridian of this solid torus and has winding one about the binding. Filling along the kernel therefore kills the generator of its first homology, so the bit is zero. Since (2) would force index three at this one end, the short version shows that this disk case cannot actually supply a surface for a retained link in $`\mathbb{RP}^3`$.
* For a disk with a double end write the turns as $`(2,n)`$ on the fiber boundary and a longitude going around the family. The added meridian kills $`2/\gcd(2,n)`$ times the old longitude in first homology. If $`n`$ is even the bit is zero. If $`n`$ is odd, $`H_1(M;\mathbb Z)=\mathbb Z/2`$ and $`x`$ is nonzero since the knot is noncontractible. Then $`x^2`$ is the nonzero mod-two Bockstein, as $`x`$ cannot lift to a $`\mathbb Z/4`$ character. Poincaré duality gives $`d_W=1`$.
* For an annulus joining two distinct noncontractible knots the domain bundle is a product with a circle as an unmarked annulus bundle, since its orientation-preserving return preserves each boundary component. Choose common product generators $`a`$ along the annulus core and $`b`$ around the parameter circle. On boundary $`i`$ write the turns as $`(1,n_i)`$, allowing reversal of the target circle coordinate independently at each end. The two relations are $`b=n_i a`$. Here $`x(a)=1`$, so $`n_1-n_0`$ is even. The bit is one exactly if $`n_1-n_0\equiv2\bmod4`$. Indeed the cyclic group generated by $`a`$ has order $`|n_1-n_0|`$ or is infinite for difference zero. The character lifts to $`\mathbb Z/4`$ exactly when the difference is divisible by four. Its failure to lift is exactly $`x^2\ne0`$, and in that case duality gives $`x^3\ne0`$ as above.

These computations involve the rotation of boundary parametrizations in the family, without counting any interior solutions through a base point. They also show why removing the common factor when specifying the filling slope matters.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
