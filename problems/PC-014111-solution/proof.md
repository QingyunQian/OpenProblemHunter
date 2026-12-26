# A degenerate null orbit would lie on a closed one-way hypersurface

The answer in the domain of outer communications $`D`$ is **no**. Take signature $`(-++++)`$ and orient $`V`$ to the future. I use the stationary KK falloff in the question in the usual differentiable sense of the source problem (in local asymptotic product frames the metric error is $`O(r^{-\epsilon})`$, its first derivatives $`O(r^{-1-\epsilon})`$, for some $`\epsilon>0`$). Only first-order control and the null energy condition will be needed for topological censorship.

## Two inputs and notation

Put $`\alpha=V^\flat`$, $`h=\alpha(W)`$. The null spinor identities give

```math
V\ne 0,\qquad \alpha\wedge d\alpha=0,\qquad
 X_i=\alpha\wedge e_i,\qquad dX_i=0,\qquad i=1,2,3.
```

Here $`X_i`$ are global bilinears. The $`e_i`$ can be chosen locally to give an orthonormal coframe on $`V^\perp/\mathbb R V`$, with $`e_i(V)=0`$. These facts also follow directly from [Katona, (30)–(31)](https://arxiv.org/pdf/2306.09933), **before** adapting any coordinate to the axial Killing field. The spinor cannot develop a zero by parallel transport for the supercovariant connection. Since $`W`$ preserves the spinor, it commutes with $`V`$ and preserves $`\alpha,X_i`$. In particular

```math
\beta_i=\iota_W X_i=h e_i-e_i(W)\alpha,\qquad d\beta_i=0 .
```

All $`\beta_i`$, $`\alpha`$ and $`h`$ descend along $`V`$, by contraction and Lie invariance. The complete $`V`$ flow identifies $`D`$ with $`\mathbb R\times\Sigma`$ for the spacelike Cauchy slice $`\Sigma`$. Indeed each inextendible null orbit meets it once and transversely. The circle acts on this orbit space, with generator $`\bar W`$.

The second input is the surjection

```math
\pi_1(E)\longrightarrow \pi_1(D)
```

from a sufficiently far stationary end $`E`$, equivalently from its spatial slice. This is KK topological censorship, [Chruściel, Galloway and Solis, Theorems 3.6 and 5.3](https://arxiv.org/pdf/0808.3233). The DOC is globally hyperbolic. The null Ricci contraction is a positive multiple of $`|\iota_k F|^2\ge0`$ on null $`k`$, since $`\iota_k F`$ annihilates $`k`$ and the Chern–Simons term has zero metric variation. For clarity on the bundle case, the large-cylinder argument is detailed below.

## Killing the periods

The timelike linear combination at infinity forces $`h\ne0`$ there. On $`\{h\ne0\}`$,

```math
\eta=\alpha/h,\qquad \eta(W)=1,\qquad d\eta=0 .
```

Indeed $`\iota_W d\eta=0`$ by invariance and $`\eta\wedge d\eta=0`$ by Frobenius. Contract the second identity by $`W`$. These same formulas hold on $`\Sigma`$ with $`\bar W`$.

There is a full $`\bar W`$ orbit inside the far spatial end. To see this, saturate a compact separating radial cut by the compact circle. The saturation is compact in $`\Sigma`$. An orbit starting sufficiently far out misses the cut and stays on the outer side. If the group parameter has period $`L`$, the integral of $`\eta`$ along this loop is $`L`$, even if the loop is multiply traversed. Thus it gives a nonzero real homology class **in the end**. By the homotopy sequence of the circle fibration over the exterior of a three-ball, $`H_1`$ of the end has real dimension at most one. Hence this orbit spans it. All the $`\beta_i`$ annihilate $`\bar W`$ on $`\Sigma`$, so have zero periods on the end, and by the surjection have zero periods on $`D`$. Write

```math
dx_i=\beta_i,\qquad x=(x_1,x_2,x_3):D\longrightarrow\mathbb R^3.
```

There is no assumption that $`x`$ is a chart, or that the original symmetry orbits are nondegenerate. In particular the argument does not invoke a quotient classification requiring that hypothesis.

## The zero leaf is closed in the exterior

First, $`W`$ never vanishes. At a fixed point the compact circle representation would preserve $`V`$ and the three $`X_i`$. It therefore fixes the null vector and acts identically on the screen $`V^\perp/\mathbb R V`$. In a null frame $`(V,U,E_i)`$ with $`g(V,U)=1`$, the only remaining freedom is

```math
E_i\mapsto E_i-z_i V,\qquad
 U\mapsto U+\sum z_i E_i-\tfrac12|z|^2V .
```

These null rotations form the additive group $`\mathbb R^3`$, with trivial compact subgroups. An isometry fixing a point with identity differential is the identity on the connected spacetime, contradicting $`h\ne0`$ near infinity. Also $`W`$ cannot be a nonzero multiple of $`V`$ at a point of $`D`$, since the entire circular orbit would then be null by commutation, contrary to causality. Thus at $`h=0`$ **some** $`dx_i=-e_i(W)\alpha`$ is nonzero.

Locally write $`d\alpha=\alpha\wedge\gamma`$. Invariance gives

```math
dh=-\iota_W d\alpha=-h\gamma+\gamma(W)\alpha .
```

On every integral leaf of $`\ker\alpha`$, vanishing of $`h`$ propagates by a homogeneous linear ODE. On such a zero leaf all $`x_i`$ are constant.

Suppose $`h(p)=0`$. Consider the connected component through $`p`$ of the closed subset

```math
\{q\in D:h(q)=0,\ x(q)=x(p)\}.
```

Call it $`N`$. At any point of this component, choose $`dx_j\ne0`$. A local Frobenius plaque lies in the indicated subset by the preceding ODE, and is open in the regular hypersurface $`x_j=x_j(p)`$ by equality of dimensions. Shrinking the neighborhood, the whole subset there is just this plaque. Hence $`N`$ is a smooth embedded hypersurface without boundary, closed relative to $`D`$ since components of closed sets are closed. Its conormal is cooriented by $`\alpha`$. Closedness here is essential. It need not be compact or have any particular closure on the horizon.

Every point in the DOC can be visited by a future timelike path from $`E`$ back to $`E`$. Choose such a path through $`p`$ and close it by a path in $`E`$, which misses $`N`$. All intersections are on the timelike part and transverse, with the same sign because $`\alpha(\dot c)<0`$. They are finite by compactness of the path and closedness of $`N`$. The loop therefore has nonzero algebraic intersection with $`N`$. This number is homotopy invariant for a closed cooriented embedded hypersurface (apply transversality to a compact homotopy). Yet the loop is homotopic to one in $`E`$ by topological censorship. This contradiction proves the claim.

## Applicability of the end argument

The product topology of an angular cut is immaterial in the large-cylinder proof of the cited theorem. For example, one can use the following covering version. Take the connected cover associated with the image of $`\pi_1(E)`$. A distinguished lifted end maps one-to-one to $`E`$. If there are other sheets, some future timelike curve must communicate between this end and another lift, in one direction or the other. Indeed every point of the cover lies on a lifted timelike end-to-end path. In the absence of any communication with the distinguished end, its DOC and the union of the communication sets between all remaining ends would partition the connected cover into disjoint nonempty open sets. Reverse time if needed so that the distinguished end is the starting one.

Choose a large cylinder in each end. Its constant-time cuts are compact downstairs and in the distinguished lift. The inward future expansion, with time component normalized asymptotically to one, is $`-2/r+o(r^{-1})`$, and the outward one is $`2/r+o(r^{-1})`$. This follows by taking the radial area derivative in the two sphere directions, with zero leading derivative along the fixed-length circle and the stationary falloff for the error. The same signs hold after time reversal. A null geodesic launched orthogonally outward from such a cut stays in that end. In local asymptotic Cartesian product coordinates the initial base velocity is radial up to $`o(1)`$. While the radius grows at speed at least $`1/2`$ and the velocities stay bounded, the integrated acceleration is $`O(\int_0^\infty (r+s/2)^{-1-\epsilon}ds)=o(1)`$, closing both estimates by continuity. One angular patch about the initial ray suffices, unwrapping the circle locally.

Fix a starting cut allowing communication, and minimize the arrival time on any other lifted cylinder. Here and in the preceding paragraph one can extend a communicating curve in the stationary ends to meet the chosen cylinders. To see attainment, cap the arrival time at one feasible value. Downstairs all candidate segments lie in the compact causal diamond between the starting cut and the target cut at the cap, using the timelike stationary lines to extend arrivals. Their lengths for a fixed auxiliary metric are uniformly bounded by global hyperbolicity (or bound the speeds using a temporal function on this compact diamond). Lift a complete auxiliary metric. The lifted segments from the compact initial cut then stay in a compact set, and the union of the other lifted cylinders is closed there. The causal limit curve argument gives a minimizer.

It is a null segment normal to the starting cut, necessarily inward there, meeting the target from the interior. The latter is a first arrival, so the segment is also normal to the target cut, hence outward at arrival. This is precisely the forbidden local minimum of flight time of [Proposition 3.3 of the same paper](https://arxiv.org/pdf/0808.3233), by the inward trapped starting cut, positive outward target expansion and null convergence. This proves surjectivity and explains why the use of topological censorship does not presuppose a global product trivialization or the timelike-span condition in the interior.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
