# A geometric test on a cylinder with one prescribed incoming Dirac mode

Work over $`\mathbb F_2`$ and orient $`Y=\mathbb {RP}^3`$ by the contact form. Put $`a=A^0_{\min}(\lambda)`$. The test below involves Riemannian spin geometry and counts of solutions to elliptic equations. In the nondegenerate case it can be applied to the individual minimizing Reeb links. There is no choice of a point through which a surface is required to pass. No ECH groups, point map, ECH differential, or previously determined spectral values are inputs.

The analytic cost is significant. In particular “sufficiently large” in the monopole comparison is used in its usual mathematical sense. The test is a geometric criterion, with no asserted effective bound on the large parameter or complexity of solving a gauge theory boundary value problem.

An [independent surface and monodromy criterion](surfaces.md) for nondegenerate forms uses only three-dimensional surface equations, end windings and loop data. In the genus-zero case with odd end indices existence of a single such surface suffices.

## 1. Data and test

Here is one useful way to find $`a`$ from the flow. If $`a_i`$ is the least period of a simple orbit of class $`i\in\mathbb Z/2`$ (take infima, with an empty infimum equal to infinity), then

```math
a=\min(a_0,2a_1).
```

Indeed any zero-class collection either contains a class-zero orbit or has at least two entries counted with multiplicity. A positive lower bound for periods follows from flow boxes. Compactness of bounded-period trajectories, allowing multiple covers in the limit, gives a minimizing set. It is either one simple contractible orbit or two class-one entries, possibly equal.

We specify a bit $`P(\alpha,L)`$ for a smooth nondegenerate contact form $`\alpha`$ on $`Y`$ with no orbit set of action exactly $`L>0`$ (all homology classes in this exclusion). Only the spin-c structure $`\mathfrak s_\xi`$ of $`\xi=\ker\alpha`$ is used. Here and below the precise analytic conventions are [Hutchings–Taubes (HT), Sections 2–3](https://arxiv.org/pdf/1111.3324) and the blown-up equations in [Lin, Sections 2–5](https://arxiv.org/pdf/1605.03140). The following instructions also fix the direction of every count.

* At the **incoming** end choose the round metric with a sufficiently small regular perturbation, with no irreducibles, a single reducible before blow-up, and simple nonzero perturbed Dirac eigenvalues there. Order the negative eigenvalues from zero downwards. Prescribe the **second** eigenline at the reducible in the blow-up, denoted by $`u_2`$. In particular we split any round multiplicities before numbering. These reference data exist by positive scalar curvature, $`b_1=0`$, and the standard small regular perturbations. In each fixed spin-c structure the flat reducible is unique modulo gauge, since two such spin-c connections differ by a closed imaginary one-form modulo gauge.
* At the **outgoing** end take the adapted metric of $`\alpha`$ from a generic compatible complex structure on $`\xi`$ (HT Section 2.2). Use HT equations (2.13) with $`r`$ sufficiently large for these data and $`L`$, generic small exact two-form and sufficiently small regular abstract perturbation as in Lemma 2.3. More explicitly, the determinant perturbation is $`\eta=-r\,d\alpha+2\mu`$ in (2.14), and in the splitting $`E\oplus E\xi`$ the line $`E`$ is topologically trivial. Use the connection $`A`$ on $`E`$, **not** the determinant connection, for the curvature integral. List the irreducible critical points $`z`$ modulo gauge with

```math
i\int_Y \alpha\wedge F_A<2\pi L .
```

Call the list $`Z`$. The same perturbation choices must be used throughout. As usual the small regular perturbation can be taken to preserve the identified critical points. This is a finite list by the three-dimensional compactness and regularity theorem (the spin-c structure is torsion).
* Interpolate on $`\mathbb R\times Y`$ from the incoming data at $`-\infty`$ to the outgoing data at $`+\infty`$, using product ends and generic interior data for the perturbed four-dimensional Seiberg–Witten equations in the product spin-c structure. For $`z\in Z`$ set $`b_z`$ equal to the parity of the isolated, expected-dimension-zero solutions with limits $`u_2,z`$. Use the usual finite-energy, blown-up limits and quotient by gauge. **Do not** divide this interpolation count by translations.
* For $`x,z\in Z`$ let $`D_{zx}`$ be the parity of the index-one trajectories **from** $`x`$ **to** $`z`$ on the translation-invariant outgoing cylinder, modulo gauge and translation (HT (2.16), $`x`$ at $`-\infty`$). Use zero for entries of the wrong dimension. These and the preceding counts are the ordinary compact zero-dimensional counts in monopole Floer theory. No broken-trajectory terms have to be added to these two particular blocks, as verified below.

The test is

```math
P(\alpha,L)=1\quad\Longleftrightarrow\quad
\operatorname{rank}_{\mathbb F_2}[D\mid b]>\operatorname{rank}_{\mathbb F_2}D. \tag{1}
```

All sufficiently large regular choices give the same bit. The rank test is entirely in terms of a short list of curvature integrals and two cylinder boundary value problems. In particular it neither runs over action cutoffs to locate a spectral value nor tests a point operation on a chain complex.

**Criterion.**

1. For nondegenerate $`\lambda`$, choose $`L`$ just above $`a`$ with no further zero-class action in $`(a,L]`$ and no orbit-set action at $`L`$. Equality holds exactly when $`P(\lambda,L)=1`$. Only one window is needed. Section 3 gives a version with just the count $`b`$ and no $`D`$.
2. For any $`\lambda`$, take smooth positive $`f_j<1`$ tending smoothly to one such that $`\alpha_j=f_j\lambda`$ is nondegenerate and has no orbit-set action $`a`$. **Keep the cutoff fixed at $`a`$.** Equality holds exactly when $`P(\alpha_j,a)=1`$ for every $`j`$, or equivalently for infinitely many $`j`$. One can use any such sequence. Nondegenerate approximation followed by arbitrarily small constant rescalings from below gives these choices. In the strict case the answers eventually all vanish.

## 2. Proof

We give the comparison in detail because counting solutions with the wrong reducible, transposing only one matrix or just detecting a low-energy critical point would give quite different tests.

### The reference end

In the Kronheimer–Mrowka hat **chain** convention, the generators are irreducibles and boundary-unstable reducibles. The latter at the reference end are exactly the negative eigenlines $`u_1,u_2,\ldots`$ of the perturbed Dirac operator. Consecutive lines in this order have relative degrees dropping by two. This is the positive scalar curvature computation of [Lin, Sections 2 and 4, including Example 4.4](https://arxiv.org/pdf/1605.03140). For clarity about the passage from the sphere example to this rational homology sphere, in the given spin-c structure there is again just one unblown reducible, its Dirac operator has no kernel by the positive scalar curvature Weitzenböck formula, and there are no irreducibles. These properties persist under sufficiently small regular perturbations. The relative index between consecutive negative lines is the real dimension two of one complex eigendirection, as in the projective-space Morse calculation on the blown-up boundary. There is no ambiguity from paths since $`H^1(Y;\mathbb Z)=0`$. Thus the reference hat differential is zero and in each of these degrees there is exactly one line.

The dual cochains have the same degree labels as their respective chain generators and the cohomological point operation raises degree by two. Under Taubes's grading-reversing isomorphism the homology-zero ECH tower corresponds, in order from its bottom, to $`u_1^*,u_2^*,\ldots`$. Indeed the reference end has a one-sided progression of degrees bounded above, and in the reversed grading the progression is bounded below. The tower has the point operation taking each step to its predecessor, with just the bottom in the kernel. See [Ferreira, Theorems 2.2–2.3](https://arxiv.org/pdf/2305.06257), or the lens-space monopole tower computation and HT Remark 3.8. The nonzero empty class is killed by this operation, so it gives the first step. This argument does not need an absolute grading convention. In particular the relevant spin-c structure is selected by the contact planes, not by guessing it from the determinant Chern class in the presence of two-torsion. Nonvanishing implies tightness, and the tight structure on oriented $`\mathbb{RP}^3`$ is unique up to contactomorphism. Equivalently the same monopole tower applies in either spin-c structure.

### The outgoing window and the cylinder

The following consequences of the comparison theorem are important here.

* By HT Lemma 2.3, the span of $`Z`$ is a **subcomplex of the hat cochains**, with no reducible required. With the specified direction of the autonomous flow, its differential on column cochains is $`D^t`$. In fact the coefficient of the incoming critical point in the differential of the outgoing one counts the downward flow between them, as in HT (2.16).
* The image of its cohomology in full monopole cohomology identifies with the image of action-$`<L`$ ECH in total ECH. This statement about **images** follows from HT Corollary 3.5(a), Lemma 3.7, (3.12)–(3.15) and Theorem 3.9. In (3.14) the second arrow is induced by the low-energy inclusion for fixed sufficiently large $`r`$. Compatibility with the full group follows by passing to the direct limit. In particular no assumption that one fixed $`r`$ works for all possible cutoffs is needed.
* To compare a cochain with the reference tower, use the dual of the chain continuation map from the round end to the outgoing end. Its value on $`u_2`$ is obtained by pairing the cochain with the continued chain of $`u_2`$. In the order irreducibles, unstable reducibles, the top right block of the hat chain cobordism matrix is precisely $`m_o^u`$, the single count of solutions from an unstable reducible to an irreducible. See [Lin, matrix following (22) and Proposition 5.6](https://arxiv.org/pdf/1605.03140). The extra boundary terms in the lower row cannot pair with a cochain supported on $`Z`$. The top left differential block on irreducibles is likewise the plain trajectory count. A product cobordism with these two sets of end data gives a continuation isomorphism on full groups.

Consequently some class from this window pairs nontrivially with $`u_2`$ exactly if there is a vector $`v`$ supported on $`Z`$ with

```math
D^t v=0,\qquad v^t b=1 .
```

This is (1) by finite-dimensional duality. A full coboundary would pair trivially since $`u_2`$ is a cycle. There is no need to test separately for incoming boundaries from outside the window.

Under the comparison this detects exactly the second tower step in the image. Indeed the filtered image is graded, so a class with a nonzero component there can be projected to that one degree while staying in the image. Conversely any class mapping under the point operation to the nonzero empty class has a nonzero component there. We obtain, for this nondegenerate input and this cutoff,

```math
P(\alpha,L)=1\quad\Longleftrightarrow\quad c_1(\alpha)<L. \tag{2}
```

For the strict inequality one can also argue directly from the infimum: a representative using the finite action-$`<L`$ list has maximum action strictly below $`L`$, and if the infimum is less than $`L`$ then some representative fits. This proves independence of the auxiliary regular data. The derivation of (2) is where the comparison with ECH is used. The test (1) itself uses only the indicated geometric counts.

### Passing to the minimum

For a nondegenerate input the action list is locally finite by nondegeneracy, a lower period bound and compactness of bounded-period orbits. Since $`c_1\ge a`$, the prescribed gap above $`a`$ and spectrality give part 1. Equivalently, in the specified window every nonempty zero-class generator has action exactly $`a`$.

For the other part, monotonicity and scaling give

```math
(\min f_j)c_1(\lambda)\le c_1(f_j\lambda)\le(\max f_j)c_1(\lambda).
```

Use the region between ordered graphs in the symplectization and [Hutchings, Proposition 4.7 and the extension by continuity](https://arxiv.org/pdf/1005.2260). Thus equality at $`a`$ forces $`c_1(\alpha_j)<a`$ for every $`j`$, and strict inequality at the original form forces $`c_1(\alpha_j)>a`$ eventually. Apply (2). The argument avoids assuming that $`A^0_{\min}`$ varies continuously, or that a particular degenerate minimizing orbit survives.

## 3. Nondegenerate version on the minimizing links

There is a useful simplification which ties the cylinder condition to the actual shortest links.

Use the $`L`$ in part 1. Keep only the minimizing collections described in Section 1. Discard a repeated hyperbolic orbit. For each remaining collection $`K=\sum_i m_i K_i`$ compute

```math
N(K)=\operatorname{lk}(K,K')+\sum_i\sum_{k=1}^{m_i}\operatorname{CZ}_\tau(K_i^k).
\tag{3}
```

Here $`\tau`$ is a global symplectic framing of the contact planes, and $`K'`$ a push along its first vector, with the same weights. The whole weighted link is null-homologous, so the linking is an ordinary integral linking of cycles. Equivalently expand it using rational self-linking and twice the pairwise rational linking with the corresponding weights. Such a framing exists since the standard tight planes on $`\mathbb{RP}^3`$ are trivial (also seen in the unit tangent model), and $`H^1(Y;\mathbb Z)=0`$ removes the choice of homotopy class. Keep only $`N(K)=2`$.

For the outgoing problem use a **preferred $`L`$-flat approximation** as in HT Definition 3.2 and Lemma 3.6. This local change preserves the short Reeb orbits and their periods along the deformation. It gives exactly one low-curvature irreducible for each retained link, identified by the curvature concentration of HT Proposition 3.1, with other low-curvature solutions for the empty set and any admissible discarded degrees. Let $`b_K`$ be the parity of the interpolating solutions from the specified second eigenline to the solution for $`K`$.

**Equality holds exactly when at least one retained $`K`$ has $`b_K=1`$.** In particular the empty list certifies strictness. The parities for tied links should not be summed.

To prove this, (3) is the grading relative to the empty set. The relative Chern number vanishes in the global framing, and the relative intersection term is just the linking with a framing push. For example one can bound the weighted cycle by a two-chain in $`Y`$ and intersect with the pushed boundary cycle. Taking parallel unmixed boundary strands realizes zero extra braid linking in the framing. This is the usual quadratic intersection formula, also obtained by clearing torsion on each component and dividing back using bilinearity. See [Ferreira, Section 2](https://arxiv.org/pdf/2305.06257) and [Hutchings, Section 3](https://arxiv.org/pdf/1303.5789). Multiplicity greater than one on a hyperbolic orbit is inadmissible.

The short chain complex has only the empty set and the admissible minimizers. Its differential strictly decreases action. No generator can have differential the empty set, since that would kill the assumed nonzero class even in the full complex. Thus the differential is zero. HT (3.3) identifies this complex at chain level with the flat low-energy cochains, so $`D=0`$ there. The homotopy back from the flat data respects inclusion into the full groups by HT Lemma 3.4(c) and the construction of Lemma 3.7. Consequently the rank test is unchanged, including when the flat data are nondegenerate only up to the cutoff. Since the continuation preserves degrees, the only possible nonzero entries of the indicated column have (3) equal to two. This proves the simplified assertion. In particular none of the autonomous trajectory counts are required in this version.

See [the detailed checks](audit.md) for an evaluation on the examples in the question, including a linking obstruction for a thin waist and an isolation argument for the oblate family.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
