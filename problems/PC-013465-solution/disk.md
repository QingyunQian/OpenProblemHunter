# Interior approximation in an arbitrary dissipative family

**Theorem.** Let $`F_\lambda`$ be a holomorphic family of polynomial automorphisms of $`\mathbb C^2`$ of constant dynamical degree $`d\ge2`$ over a complex manifold. Suppose $`|\det DF_\lambda|<1`$. Write $`B`$ for the failure of weak stability **in this family**. Then

```math
B=\overline{\operatorname{int} B}
```

relative to the parameter manifold. In particular, the assertion holds on one-dimensional parameter disks with bifurcation tested on the disk.

This supplement replaces the two independent unfolding directions at the start of the [main proof](proof.md) by two successive choices in one disk. It uses the grid, graph estimates and contact construction of that proof. The statement is related to the [announcement of Avila, Lyubich and Zhang](https://dynamist.pages.ist.ac.at/newhouse-phenomenon-in-the-complex-henon-family/) about robust tangencies at quadratic unfoldings. We give the argument needed here without assuming the announced theorem. We only conclude the assertion about interior and its approximation by nonpersistent contacts.

## 1. A disk containing both multiplier data and bifurcations

Start in an arbitrary neighborhood of a point of $`B`$. By [PC-13466, localized theorem](https://github.com/QingyunQian/OpenProblemHunter/blob/169f90414fd057cbe210dc7a1c2b049b60ae3663/problems/PC-013466-solution/window.md) and [PC-13467, lines, Section 1](https://github.com/QingyunQian/OpenProblemHunter/blob/dd6807f94bc8a3360e2980bc201a239bdd3880f3/problems/PC-013467-solution/slices.md) there is a complex disk with a quadratic homoclinic unfolding of nonzero speed. This uses [Dujardin, Corollary A.2](https://arxiv.org/pdf/2306.08160) after isolating a nonpersistent contact, even when a multiple factor also persists. The dimension theorem of PC-13467 uses no interior theorem.

Mark this saddle $`p`$ for the **entire** argument. Fix its pair of returns and the ball exponent $`\gamma>0`$ from Section 5 of the main proof, on a small neighborhood. Fix $`D_0\gamma>22`$, an integer $`P>D_0+10`$ and $`m>6P`$ as there. Here $`m`$ counts the adjustable logarithms apart from the first one. It has no relation to parameter dimension.

Use the quadratic return (2) on this disk with **one fixed sufficiently large** length parameter $`N`$, around the polynomial parameter $`c=-2`$. In the reference family $`P_c(z)=z^2+c`$ every finite cycle at $`-2`$ is repelling. Indeed $`z=w+w^{-1}`$ semiconjugates squaring to $`P_{-2}`$. On a period-$`b`$ orbit away from the two branch values this gives multiplier $`\pm 2^b`$ by differentiation, while the only periodic branch value is $`2`$ of multiplier four. The critical point is strictly preperiodic.

The construction of independent logarithms in Section 2 of the main proof works with $`c_\circ=-2`$. Namely take the distinct prime periods used there, and continue the selected branches from their critical centers to $`-2`$ while avoiding the finite exceptional sets of all these periods. The simple periodic roots at $`-2`$ and nonzero multipliers allow the same continuation argument for the independence of $`1,\log\lambda_0,\ldots,\log\lambda_m`$. For the perturbed return the indicated cycles persist as saddles on a fixed small disk. The contracting logarithms are, up to constants,

```math
\alpha_i(c)=b_iL_N\log J(t_N(c))-\log\lambda_{i,N}(c).
```

After subtraction at the center the first term tends uniformly to zero by $`L_N=O(N)`$ and $`t_N=O(e^{-\delta N})`$. This includes constant-Jacobian families. The independent difference evaluations of Section 2 therefore still work. In particular the constant, the entries and the two-row minors of the real matrix $`A(c)`$ defined there are real linearly independent on every subdisk. Recall that the rows are the coordinates of $`\alpha_i`$ in the real basis $`(\alpha_0,2\pi i)`$ for $`1\le i\le m`$.

This same small disk contains a bifurcation of the restricted family for every sufficiently large $`N`$. The repelling fixed point $`\xi(c)`$ near $`2`$ satisfies

```math
P_{-2}^2(0)=2,\qquad
 \left.\frac d{dc}\big(P_c^2(0)-\xi(c)\big)\right|_{-2}
 =-3+\frac13=-\frac83 .
```

The critical point of $`P_{-2}^2`$ at zero is quadratic. The local unstable disk of the repeller has a regular finite passage to zero. For example the numbers $`2\cos(\pi/2^{j+1})`$ tend to $`2`$ and first reach zero in $`j`$ iterates. As in [PC-13467, Section 4](https://github.com/QingyunQian/OpenProblemHunter/blob/dd6807f94bc8a3360e2980bc201a239bdd3880f3/problems/PC-013467-solution/proof.md), fix such a passage, continue the unstable disk and compare its next two iterates with the stable disk of the same saddle. The defining difference converges holomorphically to $`P_c^2(z)-\xi(c)`$, using the horizontal and vertical graph transforms near this one repeller. The double-root equations have invertible Jacobian in $`(z,c)`$ by the two nonzero derivatives. They give an isolated quadratic contact of nonzero speed, hence bifurcation by [DL, Corollary 3.6](https://arxiv.org/pdf/1305.2898). Contact is between actual saddle manifolds for the finite return, since a saddle of a return iterate has the corresponding stable and unstable germs for the original map.

Fix $`N`$ now. In a sufficiently small disk about this last bifurcation the restricted bifurcation set has Hausdorff dimension two by [PC-13467, lines, part 1](https://github.com/QingyunQian/OpenProblemHunter/blob/dd6807f94bc8a3360e2980bc201a239bdd3880f3/problems/PC-013467-solution/slices.md). The disk may be arbitrarily small. The uniformity in the next section is needed only on one such disk for this fixed $`N`$.

## 2. Choosing the adjustment parameter inside the bifurcation set

A full Lebesgue measure statement alone would not justify this choice. We prove on a disk about the indicated bifurcation that the set where

```math
\operatorname{dist}(A(c)q,\mathbb Z^m)
 \ge C(c)|q|^{-3/m}\quad(0\ne q\in\mathbb Z^2)
\tag{A}
```

fails for every $`C(c)>0`$ has dimension strictly less than two. This uses the quantitative form of the estimate in [Kleinbock, Margulis and Wang, Sections 4–5](https://arxiv.org/pdf/0904.2795), abbreviated KMW. We detail the hypotheses since the center of the disk is prescribed.

Let $`D`$ be a small disk about the chosen point with the concentric enlargement $`3^{m+1}D`$ still inside the chart. For $`Q>1`$ put

```math
u_A=\begin{pmatrix}I_m&A\\0&I_2\end{pmatrix},\qquad
 g_Q=\operatorname{diag}\left(Q^{5/(2m)}I_m,Q^{-5/4}I_2\right).
```

These have determinant one. On shrinking $`D`$ we have, for some $`C,\alpha,\rho>0`$ independent of $`Q`$ and $`0<\delta\le\rho`$,

```math
\operatorname{area}\left\{c\in D:
   g_Q u_{A(c)}\mathbb Z^{m+2}\text{ has a nonzero vector of norm }<\delta
 \right\}\le C\delta^\alpha.
\tag{B}
```


Here is a verification of (B) by KMW, Theorem 4.1. Area is doubling. The exterior coordinates of $`g_Q u_{A(c)}w`$ are real linear combinations of the constant, entries and minors above, for every primitive integral exterior vector $`w`$ in that theorem. The span has a uniform sublevel bound on all subballs of the enlargement, as checked below. Thus norms have the goodness property in that theorem by choosing a coordinate with supremum at least a fixed fraction of the supremum of the norm. By KMW, Proposition 5.4 there is a coordinate of $`u_{A(c)}w`$ not contracted by $`g_Q`$ which is a nontrivial integer combination of those functions. Indeed the coordinates used there are pure first-block wedges or wedges containing the entire first block, and both kinds have scale at least one for the displayed diagonal. By independence the supremum of such a combination on $`D`$ is bounded below uniformly, using norm equivalence on a finite-dimensional space as in KMW, Lemma 5.3. This verifies both requirements with a positive $`\rho`$.

For the sublevel bound, denote the finite-dimensional real analytic span by $`V`$. At the chosen center, jets through some finite order $`l\ge1`$ separate $`V`$, by analyticity, independence and finite dimension. On a small closed neighborhood these jets have a uniform lower norm on the unit sphere of $`V`$. Rescale any ball of center $`a`$ and radius $`r`$ there to the unit disk, dividing $`f(a+r\,\cdot)`$ by

```math
\max_{|\beta|\le l} r^{|\beta|}|\partial^\beta f(a)|,
\qquad \|f\|_V=1 .
```

The denominator is at least $`c r^l`$ when $`0<r\le1`$. The resulting functions are precompact in $`C^l`$ on the closed disk. For radii tending to zero their Taylor remainder is $`O(r)`$ in that norm and each limit is a nonzero polynomial of degree at most $`l`$. For radii bounded below the limits are rescaled nonzero analytic functions whose jets through order $`l`$ do not vanish together anywhere in the disk. Thus on a fixed finite number of patches, with uniform constants, some directional derivative of order $`j\le l`$, possibly order zero, is bounded away from zero. To see uniformity, cover the compact space of limit functions and points by finitely many product neighborhoods, using small balls in the point coordinate.

On the patches of positive order the fraction of the disk with $`|f|`$ below $`\epsilon`$ times its disk supremum in rescaled variables is $`O(\epsilon^{1/l})`$. Slice parallel to the chosen direction. On an interval where the $`j`$-th derivative has a lower modulus bound, a sublevel subset of length $`s`$ supplies $`j+1`$ points separated by at least $`s/(2j+2)`$. Their divided difference and the mean-value theorem give $`s^j\le C\epsilon`$, since the rescaled suprema are bounded. Integrate over the transverse coordinate. Order zero gives the same bound immediately. This proves the required uniform goodness even at the prescribed center.

Consider integer vectors with $`Q\le |q|<2Q`$. Whenever the distance in (A) is less than $`Q^{-3/m}`$, the transformed vector with that $`q`$ and a suitable integer first component has norm at most

```math
Q^{-1/(2m)}+2Q^{-1/4}.
```

The same estimate up to a constant holds throughout a disk of radius $`R_Q=Q^{-1-3/m}`$ about that parameter, by the bounded derivative of $`A`$. Work in the half disk so such disks stay in $`D`$ for large $`Q`$. By (B) their union has area at most $`C'Q^{-\alpha/(2m)}`$. A maximal disjoint subfamily with doubled radii for the cover therefore covers the bad centers by

```math
O\big(R_Q^{-2} Q^{-\alpha/(2m)}\big)
```

disks of radius $`2R_Q`$. For dyadic $`Q`$ the sum of their $`s`$-powers of diameters converges for some $`s<2`$, by taking $`s`$ sufficiently close to two. Failure of (A) implies membership in the limsup of these covers, since an exact integer relation repeats for every multiple. This proves the strict dimension bound.

Choose a bifurcation parameter $`c_*`$ of the restricted family in the half disk at which (A) holds. This is possible by the full dimension proved above. By the Fourier argument of Section 2 of the main proof the adjustment estimate (3) holds there.

## 3. Freeze a finite scale before returning to an unfolding

We give the remaining order of choices to justify the passage between nearby parameters.

1. At $`c_*`$ keep $`p`$ and its fixed pair. Choose the chain of transverse connections through the marked saddles of Section 1 and back to $`p`$. They exist for any such saddles and persist locally. The constants $`b_*`$ and the local passage bounds of (11) in the main proof can now be fixed on a neighborhood. Choose the padding proportion and the constants of (14) as in Sections 5 and 8 there. In particular the exponent $`P`$, the two-sided bounds on visiting times and the fixed pair were chosen before the grid.
2. Take a sufficiently large **finite** $`H`$ and restrict to a small open neighborhood of $`c_*`$. For this $`H`$ there are finitely many allowed visiting vectors. Each logarithmic sum varies by at most $`H^{-P}`$ on a sufficiently small neighborhood, uniformly in this finite list. Thus all the targets in (3) can still be approximated with error $`2H^{-P}`$ there, using the same time bounds. No Diophantine property of every point in the neighborhood is asserted. The slack between $`P`$ and $`D_0+10`$ permits this factor of two. Choose the polynomial grid in Section 3 of the main proof for this $`H`$.
3. Since $`c_*`$ is a bifurcation **of the disk**, the same contact reduction as in our first paragraph gives an arbitrarily nearby quadratic homoclinic unfolding of nonzero speed on the disk. Its saddle may differ from $`p`$. Center a **new** quadratic return here. Its length can be taken arbitrarily large after fixing $`H`$ and the neighborhood in step 2. The scaled parameter disks then lie in that neighborhood and (12) of the main proof holds for the fixed grid with all the required small errors.
4. Complete the initial contact as in Section 6 of the main proof. Montel's theorem uses three repelling targets in the new polynomial grid. The incoming horizontal piece first comes from a repeller of the new polynomial return. At the resulting contact the final inclination argument there approximates this piece, in the parameter disk, by an image of the unstable axis of the **original** $`p`$. This requires just a transverse connection from $`p`$ to the source of the horizontal piece. It does not require that the new quadratic unfolding was a tangency of $`p`$. The new terminal charts can have arbitrarily large fixed distortion. As in Section 7 it is absorbed by the two conversion factors and the choice of the minimal prefix lengths, after the small parameter circle has been chosen. The relative constants of (13) are controlled by branch distortion and by making the conversion factors vary by less than a fixed fraction of their values at the contact.
5. Sections 7–9 of the main proof now give a nonempty open set in the disk. In brief, the scale adjustment can be used at each step for the current complex ratio of transverse derivatives. For any translation of the grid one of the tails then cancels to $`o(r)`$ in the stable coordinates, where $`r=(e^{2\pi H}H^2)^{-1}`$. The stopping rule for the other tail restores (14). All errors are uniform in the prefixes for the same fixed $`H`$. The critical value of the limiting pair of graphs vanishes at the selected parameter and is nonzero on the common larger circle. The actual saddle completions therefore give isolated contacts converging to the parameter, excluding stability.

Finally if the disk is inside a larger parameter manifold, each disk coordinate used in this procedure is locally a holomorphic coordinate on a smooth embedded disk, after restrictions. Extend it to a product neighborhood, taking the extra coordinates constant on the disk. The finitely many chosen passages, small-error bounds with slack and the strict initialization inequalities hold on a smaller product. Uniform convergence of the graphs for all completions, with a geometric tail estimate, preserves the nonzero critical values on the chosen circle for the other coordinates sufficiently small. Equivalently, first preserve the boundary lower bound for the two reference disks and use the uniform prefix estimate of Section 7 for all their completions. The selection and approximation now work on an ambient open set using these parallel disks. Each selected point is a limit of isolated contacts on its disk and therefore belongs to the ambient $`B`$ as well. In particular, the step from one to several parameters does not infer ambient interior just from relative interior in a subfamily.

This proves the theorem since the initial neighborhood was arbitrary and $`B`$ is closed. Combining with the line assertion of PC-13467, at an ambient bifurcation off $`|J|=1`$ even the bifurcation locus of almost every line through it has interior accumulating there. For $`|J|>1`$ use the inverse family throughout.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
