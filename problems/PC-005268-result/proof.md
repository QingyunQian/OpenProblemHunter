# Equal multiscale symmetry groups can hide opposite local handedness

Obstruction to a symmetry-group-only criterion, even for three monochromatic standing modes and a fixed pseudoscalar.

Two vacuum solutions have the same embedded dynamical group, the same interaction volume and positive integrated pseudoscalar. One has strictly uniform sign and the other has both signs on open sets. Positive rescaling can even match the integrals.

## Field and sign

Use units with light speed and fundamental angular frequency one. In fixed Cartesian coordinates set

```math
E_a(r,t)=e_x(\cos z-a\cos y)\cos t+e_y\cos(2x)\cos(2t)+e_z\cos(3y)\cos(3t).
```

Every spatial coefficient $`F_j`$ is transverse and satisfies $`\nabla^2 F_j=-j^2 F_j`$. Take $`B=-\sum_j (\nabla\times F_j)\sin(jt)/j`$ to satisfy both vacuum curl equations and both constraints. We use the electric trajectory as in the question.

For $`E=\sum C_j e^{-ijt}`$ choose the real triad

```math
h=8\operatorname{Re}[(C_1\times C_2)\cdot C_3^*].
```

It is independent of time origin, odd under improper orthogonal actions on the polarization coordinates and invariant under proper ones. A nonzero value excludes any local improper symmetry even combined with a shift or reversal of time. Here

```math
h=(\cos z-a\cos y)\cos(2x)\cos(3y).
```

In $`|x|,|y|\le 1/10,\ |z|\le\pi/3`$ the last two factors are strictly positive. At $`a=1/4`$ the first is at least $`1/4`$. At $`a=3/4`$ it is positive at the origin and negative near $`(0,0,\pi/3)`$, with strict interior witnesses by continuity. Nonetheless its average over $`z`$ at every fixed $`x,y`$ is at least $`3\sqrt3/(2\pi)-3/4>0`$. Thus a uniform spatial integral of this response is actually positive in both cases. Multiplying a whole field by a positive constant multiplies that integral by its cube while preserving both the group and signs.

## Exhausting the stabilizer

Allow independent fast $`U\in O(3)`$, slow $`r\mapsto Sr+b`$ with $`S\in O(3)`$ and $`t\mapsto\epsilon t+\tau`$, $`\epsilon=\pm1`$. Demand $`UE_a(Sr+b,\epsilon t+\tau)=E_a(r,t)`$. Equality on the box implies the global analytic identity. Comparing first-harmonic sine terms forces $`\tau=m\pi`$. Comparing all cosine terms forces $`U`$ diagonal with entries $`u_j=\pm1`$ by the three nonzero polarization lines. Frequency two fixes the first row of $`S`$ to $`\pm e_x^T`$ by spatial Fourier support. Frequency three similarly fixes the second row to $`\pm e_y^T`$, hence $`S`$ is diagonal. No permutation, including an interchange of the two first-harmonic wavevectors, remains.

Write $`d_j=u_j(-1)^{jm}`$. The exact remaining conditions are

```math
2b_x\in\pi\mathbb Z,\quad \cos(2b_x)=d_2,\quad
3b_y\in\pi\mathbb Z,\quad\cos(3b_y)=d_3,\quad
b_y,b_z\in\pi\mathbb Z,\quad\cos b_y=\cos b_z=d_1 .
```

Indeed the two first-harmonic spatial waves must separately transform with sign $`d_1`$. These conditions are sufficient by substitution and independent of every $`a>0`$. Intersecting with operations preserving the interaction box, or restricting to proper rotations or shifts only, preserves equality. On the box $`b=0`$ and the fast determinant is always positive. Even the unrestricted conditions give $`d_3=d_1`$, though translations in $`x`$ that flip $`d_2`$ need not preserve the box.

## What the symmetry test can certify

An operation preserving the region and reversing the chosen local pseudoscalar forces paired opposite signs wherever it is nonzero. Its absence allows a net signal. In this family the sharp threshold for loss of uniform positive sign as $`a`$ increases is $`a=1/2`$ (zeros allowed at equality), strictly inside a single symmetry type. The equality proof also applies to tests based on the abstract group, its embedding, and the positions of its fixed orbits together. A reconstruction using for example the spatial amplitudes would evade this obstruction.

## Context and sources

The review by Neufeld et al. motivates a multiscale criterion. Spatial balancing of opposite signs is already familiar in synthetic chiral light, e.g. [Structuring the local handedness of synthetic chiral light](https://doi.org/10.1088/1367-2630/acf150). The extra step here is equality of the entire stabilizers without any change of coordinates. No prior Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5268) · [arXiv 2503.19433](https://arxiv.org/abs/2503.19433)
