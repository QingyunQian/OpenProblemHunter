# Binary trace-norm monotonicity suffices for all noninvertible qubit maps

Both implications for arbitrary pairs of qubit channels. This includes moving affine images and all singular ranks without differentiability or an image nesting hypothesis.

There exists a positive trace-preserving postprocessing if and only if the earlier output dominates the later output in trace norm on every Hermitian input. I give a one-scalar matrix pencil test and an explicit positive extension. The construction reduces the missing Bloch coordinates to a single affine scalar functional.

## Reduction to one affine slice

Fix the channel pair $`S,T`$ in time order. Necessity follows from the Jordan decomposition of a Hermitian input to the propagator, the triangle inequality and preservation of positive traces. Conversely, norm dominance gives $`\ker S\subseteq\ker T`$ on Hermitian matrices, hence on all matrices by separation into Hermitian parts. Thus on the real Hermitian image the rule $`S(X)\mapsto T(X)`$ is well-defined, real linear, trace preserving and contractive.

Use coordinates $`(t,x)`$ for $`(tI+x\cdot\sigma)/2`$. The trace norm is $`\max(|t|,|x|)`$ and positivity means $`t\ge|x|`$. Write the earlier trace-one image of **all Hermitian trace-one inputs** as $`p+U`$, with $`U`$ a linear subspace and $`p\perp U`$. It contains a density matrix and hence $`|p|\le1`$. The later vector there is $`Au+y`$ on input $`p+u`$. In practice if the two channels have Bloch data $`(M_s,b_s),(M_t,b_t)`$, first check the kernel inclusion on the linear parts. Then $`U={\rm ran}\,M_s`$, $`p=\Pi_{U^\perp}b_s`$, $`A M_s=M_t`$ on the indicated range, $`y=b_t-A(b_s-p)`$.

For every $`u\in U`$ the hypothesis is exactly

```math
|Au+y|^2\le\max(1,|p|^2+|u|^2).
```

The homogeneous trace-zero inequality follows by scaling to infinity.

## A common slope

Set $`r^2=1-|p|^2`$. There exists $`\lambda\in[0,1]`$ such that

```math
|Au+y|^2\le\lambda |u|^2+\delta,\qquad \delta=1-\lambda r^2 .
```

Here is an elementary convex proof. Let $`F(t)`$ be the maximum of the left side on $`|u|^2\le t`$. The function is concave on $`[0,\infty)`$. Indeed lift to a real positive semidefinite matrix $`X`$ on $`U\oplus\mathbb R`$ with last entry one and upper block trace at most $`t`$, maximizing the linear functional of $`[A\ y]^T[A\ y]`$. Every extreme point has rank one. At rank at least two a nonzero symmetric perturbation on the support preserving the two scalar constraints exists by dimension and works in both signs for small magnitude. Compactness gives an extreme maximizer. This proves exactness, and mixing feasible lifts gives concavity.

Now $`F(t)\le1+(t-r^2)_+`$. If $`r=0`$ take $`\lambda=1`$. Otherwise every right secant slope from $`(r^2,1)`$ to the graph is at most one, every left one is nonnegative, and every right one is at most every left one by concavity and $`F(r^2)\le1`$. Choose $`\lambda`$ between these sets in $`[0,1]`$. This proves the common bound. Equivalently test the single pencil

```math
{\rm diag}(\lambda I_U,\delta)-[A\ y]^T[A\ y]\succeq0 .
```

Indeed homogenize the bound, including zero last coordinate by continuity.

## Explicit extension

For $`v\in U^\perp`$ and $`\delta>0`$ send the vector $`u+v`$ at trace one to

```math
Au+y\,\frac{1-\lambda+\lambda p\cdot v}{\delta}.
```

At $`v=p`$ it agrees with the prescribed value. The homogeneous pencil bounds its squared norm by

```math
\lambda |u|^2+\frac{(1-\lambda+\lambda p\cdot v)^2}{\delta}
 \le\lambda(|u|^2+|v|^2)+1-\lambda ,
```

by weighted Cauchy-Schwarz, since $`\delta=1-\lambda+\lambda |p|^2`$. Thus the full ball maps into the ball. If $`\delta=0`$ then $`y=0`$ and use just $`Au`$. Extend the affine rule to all traces by multiplying the constant term by $`t`$ and keeping the trace coordinate fixed. Its complex-linear extension is positive and trace preserving by the qubit cone description. It agrees on the whole image by linearity. This includes a one-point slice and a full-dimensional slice. Applying this construction separately to every ordered pair proves the assertion.

## Context and sources

The Pauli case in Siudzińska and two-level time-local criteria in Théret, Lombard-Latune and Sugny motivate the question. The proof below is a direct real affine extension argument on the Bloch ball. I found no earlier Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15929) · [arXiv 2104.06489](https://arxiv.org/abs/2104.06489) · [arXiv 2502.15498](https://arxiv.org/abs/2502.15498)


## Revision of 25 December 2026

The extra note gives a physical channel pair where the naive projection fails, and derives the affine coefficient as a weighted projection.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
