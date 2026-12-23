# PC-6604 | A finite homology prescription and certified bifurcations

I give an algorithmic answer to the integral homology part, including a way to tabulate the answer simultaneously over mass parameters. It produces a finite **superset** of genuine bifurcations. I give sufficient tests for genuineness including a direct computation in the full constrained space at all collinear relative equilibria. I do not infer triviality from equal Betti numbers.

## Finite tables, with infinity left out of the fibers

Set $`\ell=|L|>0`$ and rotate to $`L=\ell e_3`$. For each unordered pair introduce $`u_{ij}>0`$ with

$$
u_{ij}^2\sum_a(q_i^a-q_j^a)^2=1.
$$

Append the nine vector-component equations in the question (center, total momentum and angular momentum) and

$$
\sum_i |p_i|^2/(2m_i)-\sum_{i<j}Gm_im_j u_{ij}=h<0 .
$$

Clear positive denominators. Positive inverse distances give a graph homeomorphic to the original family. Use its projection to $`(m_1,\dots,m_n,\ell,h)`$ with $G$ fixed. The following is a finite algorithm for each $n$.

1. Apply semialgebraic Hardt triviality to this projection, including the empty fibers. Refine the finite parameter partition by cylindrical cells with $h$ last. Over each base cell there are finitely many ordered continuous energy sections and intervening sectors, including the two end sectors. For fixed parameters the family is a product over each open sector. **No properness** of the original projection is required. In particular looking only at critical points in the finite part is unnecessary.
2. For each cell, choose a sample fiber $F$ and map all its coordinates together by $`x\mapsto x/\sqrt{1+|x|^2}`$. Triangulate the compact closure compatibly with the image and its omitted part. Keep a face of the triangulation in a list $P$ precisely when its relative interior lies in the image. This marks the omitted set even when omission is caused by momenta or inverse distances going to infinity. Do not use the homology of the compact closure.
3. Form a matrix $`D_j`$ with columns all strict chains $`\sigma_0<\cdots<\sigma_j`$ in $P$, rows the chains of length $j$, and coefficients $`(-1)^i`$ for deletion of position $i$. Take $`D_0=0`$. In an integral kernel basis for $`D_j`$ put the columns of $`D_{j+1}`$ into Smith form with nonzero factors $`s_1,\dots,s_k`$. The table entry is

$$
H_j=\mathbb Z^{\,\#\mathrm{cols}(D_j)-\mathrm{rank}D_j-k}
\oplus\bigoplus_{i=1}^k\mathbb Z/s_i.
$$

Use unimodular transformations for the kernel, since a rational nullspace cleared column by column can miss torsion.

To verify step 3, in the barycentric subdivision each point has a unique positive support chain. Its last face is the carrier in the old complex. For an included point that last face is kept. Multiply coefficients of omitted faces by $1-t$ and renormalize by the remaining sum. The carrier remains included at every time and the denominator stays positive. This gives a strong deformation retraction onto the order complex of $P$. It computes ordinary integral homology of the actual noncompact fiber. For constructive termination one can even enumerate descriptions of finite partitions, trivializing homeomorphisms and compatible triangulations with real algebraic coefficients, testing them by real closed field quantifier elimination. Existence by the semialgebraic theorems and transfer guarantees termination. One can include $`G>0`$ as a parameter for this purpose. Locating an arbitrary real input in a table requires exact sign comparisons. No practical complexity bound is implied.

## Rejecting spurious candidates

If adjacent or section groups differ, the section is genuine. A stronger test computes, at a candidate $c$, the groups

$$
H_*(\{c-\delta<h<c+\delta\},\{h=c\};\mathbb Z)
$$

inside the fixed-angular-momentum space. Use a simultaneous triangulation with the central fiber marked. The retraction preserves that fiber because its last face stays fixed, so the corresponding quotient chain complex works. Apply Hardt with parameter $`\delta>0`$ to this pair, taking the first sector above zero. A nonzero group there prohibits a product even for abstract topological trivializations. This test includes changes in how the fiber sits in a tube and requires no localization of escaping configurations.

## All orderings of collinear relative equilibria

Here is a local certificate independent of escape at the same energy. In an ordering fix the center of mass and minimize

$$
U(x)+\tfrac12\omega^2\|x\|_m^2,\qquad
U=\sum_{i<j}Gm_im_j/|x_i-x_j|
$$

in the ordered chamber, with $`\omega>0`$. Strict convexity, collisions and coercivity give exactly one minimizer. Its equation is $Ax=\omega^2 x$, where

$$
(Af)_i=\sum_{j\ne i}Gm_j(f_i-f_j)/|x_i-x_j|^3.
$$

Use the mass inner product throughout. Scaling from $\omega=1$ gives $`x=\omega^{-2/3}x^{(1)}`$, so $`\ell=\omega\|x\|_m^2`$ fixes $\omega$ uniquely and $`h=-\omega^2\|x\|_m^2/2`$ by homogeneity. Reversal duplicates the orbit.

On centered vectors $A$ has lowest eigenvalue $\omega^2$, simple. Indeed pass to consecutive differences. Column $j$ of the conjugated operator is obtained by differencing $A$ applied to a unit step after $j$. On the left of that jump its values are negative and strictly decrease toward the jump, and on the right positive and strictly decrease away from it. Thus all off-diagonal entries are negative. Subtract this matrix from a sufficiently large multiple of the identity and apply Perron–Frobenius to the positive eigenvector of gaps.

In the rotating frame use $`v_i=p_i/m_i-\omega e_3\times q_i`$. At $`q_i=(x_i,0,0)`$ and $v=0$, write the variations as $`(X,Y,Z)`$ and $V$. The angular constraints linearize to

$$
\langle x,Z\rangle=0,\quad\langle x,V_z\rangle=0,\quad
\langle x,V_y\rangle=-2\omega\langle x,X\rangle .
$$

They are independent. Completing the square in $`H-\omega L_z`$ gives the constrained Hessian form

$$
\|V\|^2+\langle X,(-2A-\omega^2)X\rangle+
\langle Y,(A-\omega^2)Y\rangle+\langle Z,AZ\rangle.
$$

The eliminated component of $`V_y`$ adds $`4\omega^2\|X_\parallel\|^2`$ along $x$. Hence precisely $n-2$ directions are negative, and the sole null direction is rotation $Y\parallel x$. The fixed-$`L`$ manifold has dimension $6n-9$, so the positive dimension is $5n-8$.

By the Morse–Bott lemma the central level is locally a line times a cone on $S^{n-3}\times S^{5n-9}$. Its local homology has extra degrees by the reduced homology of the link, shifted twice. Nearby regular levels are manifolds. Regular values exist arbitrarily near by Sard's theorem (the rotation action on centered phase data at nonzero $L$ has no infinitesimal stabilizer). Thus these levels are genuine even if global homology changes at different locations cancel.

This last argument supplies explicit certified entries without claiming novelty for the classical collinear central configurations. Degenerate equilibria and homologically invisible changes at infinity can still leave undecided sections. For background see [Albouy](https://perso.imcce.fr/alain-albouy/Albouy_inventiones93.pdf), [the general integral-manifold problem](https://link.springer.com/article/10.1007/s10884-021-09979-z) and [semialgebraic triviality](https://indico.ictp.it/event/a04204/session/10/contribution/7/material/0/0.pdf).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
