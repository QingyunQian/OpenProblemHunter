# Degeneracy of the product-only Hofer near-periodicity definition

The sequence does not approach the reference form in the uniform conformal sense. If ‖hᵢ‖∞ → 0 were imposed, the period-collapse construction would fail. No conclusion about the intended scarcity question follows.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9888#issuecomment-8114782158) discusses the limitation and motivates this revision.

## Exact criterion

Fix the coorientation. Let $`\mathcal H`$ denote the set in PC-6600. The following conditions are equivalent.

1. $`\mathcal H\ne\varnothing`$.
2. Some contact form defining the cooriented structure has a periodic Reeb flow, with a common positive period on all of $`Y`$.
3. There is a circle action preserving $`\xi`$ with infinitesimal generator positively transverse to $`\xi`$.
4. $`\mathcal H=\Lambda_+(Y,\xi)`$.

In fact the common periods in the witness for (4) can be prescribed as **any** positive sequence tending to zero.

Condition (1) gives (2) by taking any one member of the witnessing sequence. A periodic Reeb action preserves its form by Cartan's formula, giving (3). Conversely, write $`X`$ for the generator in (3), normalized with period one. For any positive defining form $`\lambda`$, the form $`\alpha=\lambda/\lambda(X)`$ is invariant by uniqueness of a defining form with value one on $`X`$. Hence $`\iota_X d\alpha=\mathcal L_X\alpha-d(\alpha(X))=0`$, giving (2).

Now suppose $`\alpha`$ in (2) has common period $`P`$. For any $`\lambda\in\Lambda_+(Y,\xi)`$, write $`\alpha=e^b\lambda`$ with smooth real $`b`$. For $`c>0`$ the defining equations of the Reeb field give

```math
 R_{c\alpha}=c^{-1}R_\alpha,\qquad
 \phi^t_{c\alpha}=\phi^{t/c}_{\alpha}.
```

Choose $`T_i>0`$ tending to zero and set $`h_i=b+\log(T_i/P)`$. Then

```math
 e^{h_i}\lambda=(T_i/P)\alpha,\qquad
 \phi^{T_i}_{e^{h_i}\lambda}=\mathrm{id},\qquad
 T_i\|h_i\|_\infty\le T_i\left(\|b\|_\infty+
             |\log (T_i/P)|\right)\longrightarrow0 .
```

This proves (4), which implies (1) since the cone is nonempty.

## Category and examples

For any fixed positive defining form $`\alpha`$, the map $`b\mapsto e^b\alpha`$ is a homeomorphism from $`C^\infty(Y,\mathbb R)`$ onto the cone. The inverse is $`\lambda\mapsto\log\lambda(R_\alpha)`$ and is continuous by compactness and positivity. The source is a nonempty Fréchet space and hence Baire. Thus the whole cone cannot be contained in a countable union of nowhere dense subsets. The precise answer is that meagerness holds **exactly in the absence** of the action in (3).

On $`S^{2d-1}\subset\mathbb C^d`$, $`d\ge2`$, use

```math
 \alpha=\sum_{j=1}^d (x_j\,dy_j-y_j\,dx_j).
```

It is contact because it is the contraction of the ambient symplectic form $`d\alpha`$ with half the radial field, transverse to the sphere. The field $`X(z)=iz`$ has $`\alpha(X)=1`$ and $`\iota_Xd\alpha=-d|z|^2`$ vanishing on tangent vectors. So $`P=2\pi`$ works. This disproves the proposed universal assertion in every dimension asked for.

Even forms on the same sphere whose flows are far from being periodic in the sense of orbit closure are included. For instance on $`S^3`$ divide $`\alpha`$ by $`p|z_1|^2+q|z_2|^2`$, with $`p,q>0`$ and $`p/q`$ irrational. The independent phase rotations with speeds $`p,q`$ preserve this new form and its value on their generator is one, so they give its Reeb flow. No orbit with both coordinates nonzero closes.

## What a noncollapsing condition changes

The product alone is the condition displayed both in [Irie, Definition 7.4](https://arxiv.org/pdf/2512.05523) and in the contact case of [Chaidez and Tanny, Definition 5.18](https://arxiv.org/pdf/2312.17211). The example uses $`h_i\to-\infty`$ uniformly. In any dimension, $`\inf_i T_i>0`$ together with the product condition would force $`h_i\to0`$ uniformly. Here is a geometric way to detect the distinction in dimension three.

**Volume bound.** Suppose $`Y`$ is connected, closed and three-dimensional. Let $`k`$ be the exponent of $`\operatorname{Tor}H_1(Y;\mathbb Z)`$ (take 1 for trivial torsion). For any contact form $`\beta`$ with common period $`T`$, write $`V(\beta)=\int_Y\beta\wedge d\beta`$ in the contact orientation. Then

```math
 \frac{k T^2}{V(\beta)}\in \mathbb Z_{>0},\qquad V(\beta)\le kT^2 .
 \tag{1}
```

There is no primitivity requirement on $`T`$.

**Proof.** Average any closed one-form $`\eta`$ along the circle action $`a(t,y)=\phi_\beta^{Tt}(y)`$, $`t\in\mathbb R/\mathbb Z`$. Its average $`\bar\eta`$ represents the same class because each flow map is isotopic to the identity. By invariance and closedness, $`\bar\eta(R_\beta)`$ is constant. Its value is zero, since

```math
 \bar\eta(R_\beta)V(\beta)=\int_Y\bar\eta\wedge d\beta=0
```

by Stokes. Hence the orbit cycle $`\gamma:t\mapsto a(t,y_0)`$ pairs to zero with every real cohomology class of degree one. Its integral class is torsion. Choose a smooth integral singular two-chain $`S`$ with $`\partial S=k\gamma`$, using the circle fundamental cycle to represent $`\gamma`$.

Sweep $`S`$ by the action. The resulting three-chain $`a_*([S^1]\times S)`$ is a relative cycle modulo the embedded image circle $`C`$ of $`\gamma`$, since its boundary lies in $`C`$. The map $`H_3(Y;\mathbb Z)\to H_3(Y,C;\mathbb Z)`$ is an isomorphism by the long exact sequence. Consequently this cycle has an integer degree $`j`$. The volume form vanishes on $`C`$, so integrating over the cycle gives $`jV(\beta)`$. On the product we have $`a^*\beta=T\,dt+\beta`$, suppressing the projection. Direct integration gives instead

```math
 j V(\beta)= T\int_S d\beta=T k\int_\gamma\beta=kT^2 .
```

This proves (1).

For $`\beta_i=e^{h_i}\lambda`$, with $`r_i=\|h_i\|_\infty`$, we therefore have

```math
 e^{-2r_i} V(\lambda)\le V(\beta_i)
 =\int_Y e^{2h_i}\lambda\wedge d\lambda\le kT_i^2 .
```

Thus if $`T_i\to0`$, necessarily $`r_i\ge\log(1/T_i)+\tfrac12\log(V(\lambda)/k)`$. The rescaling construction has the sharp logarithmic rate up to an additive constant. Conversely a positive lower bound on the volumes already rules out collapsing periods. In this dimension, among sequences satisfying the product condition, a positive lower volume bound is equivalent to uniform convergence $`h_i\to0`$. The reverse implication follows immediately from the volume integral. The category question with this extra constraint is not decided here.

## Independent checks

The [symbolic test](check.py) restricts the weighted sphere example to coprime integer speeds. In coordinates $`r=|z_2|^2`$ and the two phases the unsigned volume density is $`(p(1-r)+qr)^{-2}`$. The test integrates it and verifies (1) with $`k=1`$ and $`T=2\pi l`$ by checking the integer $`l^2pq`$. It also checks the limit for the choice $`T_i=P e^{-i}`$.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
