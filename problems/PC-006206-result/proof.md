# Exact qubit bounds, a dimension-six cutoff and a counterexample to real-state attacks

All three fidelity models for qubits. Exact endpoint and failure of Supplemental II.C for independent tests. A certified converging formula at arbitrary dimension for all three models.

At $`\epsilon=1/d`$ independent clicks give $`W_{\max}=32(d-1)^2/d^3`$ for $`2\le d\le6`$. The doubly flat states switch from global maxima to local minima at $`d=7`$. For $`d=3`$ even arbitrary feasible tests with a real local state miss $`128/27`$. The two complete qubit models have identical optima, while the click model has a separate Bloch-axis transition.

## One laboratory is enough

Put all $`2d`$ click probabilities in one vector $`p`$. A product gives $`p_A\cdot p_B\le(\|p_A\|^2+\|p_B\|^2)/2`$. Conjugating the second laboratory identifies the feasible sets, and copying by conjugation realizes equality. Convexity allows pure states, also if the original product includes mixed states. Compactness gives a maximum. Separate settings can now be optimized independently at a fixed state. This reduction keeps the complete POVM constraints where required.

## Two outcomes, including nonprojective effects

Write $`a=1-2\epsilon`$, $`u=\sqrt{1-a^2}`$. For a target axis $`e`$, write the positive-label effect as $`[(1+t)I+m\cdot\sigma]/2`$. Thus $`|m|\le1-|t|`$ and the average and worst tests give respectively $`m\cdot e\ge a`$ and $`m\cdot e\ge a+|t|`$. For a unit Bloch vector $`r`$ set $`x=|e\cdot r|`$. The greatest absolute contrast is

```math
C(x)=\begin{cases}ax+u\sqrt{1-x^2},&x<a,\\1,&x\ge a.\end{cases}
```

Indeed for $`x<a`$ the unconstrained direction of maximum projection violates the axial constraint, so an upper bound is

```math
|t|+ax+\sqrt{(1-|t|)^2-a^2}\sqrt{1-x^2}.
```

Its derivative in $`|t|`$ is nonpositive since $`x<a`$. A tilted projective measurement attains the result under either test. For $`x\ge a`$ align the axis with the state up to sign. This also explains why using up a slack fidelity budget can be suboptimal.

The collision is $`(1+C^2)/2`$. As a function of $`y=x^2`$, the square is concave nondecreasing, by expanding into an affine term and $`2au\sqrt{y(1-y)}`$ joined to its constant cap. The two orthogonal axes have $`y_1+y_2\le1`$. Jensen and the bisector give exactly

```math
W=1+C(1/\sqrt2)^2.
```

For example, at $`a>1/\sqrt2`$ the two optimal measurement axes tilt toward the bisector through angle $`\arccos a`$.

## Independent rank-one tests

For ideal probability $`p`$ the largest click is

```math
g(p)=\begin{cases}(\sqrt{(1-\epsilon)p}+\sqrt{\epsilon(1-p)})^2,&p<1-\epsilon,\\1,&p\ge1-\epsilon.\end{cases}
```

Resolve the state parallel and perpendicular to the target and use the triangle inequality, with equality by matching phases. At $`p=0`$ use the state as the transverse vector. Thus only the ideal probabilities enter. Write $`h=g^2`$.

For a qubit the sum $`h((1+x)/2)+h((1-x)/2)`$ equals

```math
F(y)=[1+u^2+(1-2u^2)y+2u\sqrt{1-y}]/2
```

for $`y\le a^2`$. Above that point it decreases, since the first click has saturated and the second falls. Any component above that point may be reduced by parking excess squared length in the unused perpendicular Bloch component. Concavity on the remaining interval gives exactly $`W=2F(y_*)`$ where

```math
y_*=\begin{cases}\min\{a^2,1/2,1-[u/(1-2u^2)]^2\},&0\le u<1/2,\\0,&u\ge1/2.\end{cases}
```

This follows by differentiation with both components taken equal. At $`u=0`$ use the linear limit. The transverse component is physically essential when $`y_*<1/2`$ and the maximum is strict.

## A sharp change in dimension

Now set $`\epsilon=1/d`$, $`b=d-1`$. The tangent at $`1/d`$ is

```math
T(p)=16b[1+d(d-2)p]/d^4.
```

For $`p=x^2/(x^2+b)`$, $`0\le x\le b`$, direct expansion gives

```math
d^4(x^2+b)^2(T-h)=(x-1)^2[A(x-1)^2+Dx],\qquad
A=b^2(16b-d^2),\quad D=8b^2(8b-d^2).
```

Indeed the left side is $`16b(b^2x^2+b)(x^2+b)-d^2 b^2(x+1)^4`$. For $`2\le d\le6`$ both coefficients are positive. On the remaining interval $`h=1`$ and $`T`$ is nondecreasing. Equality requires $`p=1/d`$, including the capped case for $`d=2`$. Summing the tangent gives the stated value. For $`d\ge7`$ the sign near $`x=1`$ reverses strictly away from that point. Thus every state flat in both bases is a local minimum of the test-optimized function, strict transverse to the set with those probabilities. There are nearby perturbations changing a probability, so none is a global maximum.

Doubly flat states exist in every dimension. Take amplitudes $`d^{-1/2}\exp(\pi i j(j+s)/d)`$ with $`s=0`$ for even and $`1`$ for odd $`d`$. This sequence is periodic and each nontrivial cyclic autocorrelation vanishes by summing a geometric progression. Fourier intensities are therefore flat. Use the two-dimensional tilt prescribed by $`g`$ for each independent projector and conjugate for Bob.

For three dimensions one can simply take $`(1,1,e^{2\pi i/3})/\sqrt3`$. Every real state flat in the first basis has zero-frequency probability $`1`$ or $`1/9`$ in the other, excluding equality even if every projector is reoptimized. This includes the real one-parameter family in (S.47). Feasibility is no issue, as the normalized nonnegative transverse directions in (S.48)–(S.51) exist, for instance with a generic positive $`\mu<\nu`$ and $`d=3`$. The maximum over real states is continuous in $`\epsilon`$ by compactness and continuity of $`g`$, so a strict gap persists on a one-sided neighborhood. In fact for odd $`d=5`$ the same obstruction works because a signed sum of five ones cannot have square five. These comparisons concern the physical witness evaluated on projectors, independently of any typesetting of the scalar expressions in the supplement.

## Certified all-dimensional evaluation

Here is a quantitative formula also where no simplification was obtained. Use a Euclidean $`\delta`$-net $`S`$ of the complex unit sphere and a max-norm $`\delta`$-net $`V`$ of $`[0,1]^d`$. For example round Cartesian coordinates with mesh $`\delta/(2\sqrt{2d})`$ on the sphere and renormalize nonzero points. In the independent case maximize the above sum of $`h`$ on $`S`$. This lower value misses by at most $`8d\delta`$, since for fixed effects every probability changes by at most $`2\delta`$.

For complete tests at a point $`s\in S`$ let $`H(v)`$ be the support function of feasible probabilities in one setting. With $`U_j`$ the target rays as projectors and $`P=ss^\dagger`$ it is

```math
\min_{Y,\lambda}\{\mathrm{tr}Y-(1-\epsilon)\sum_j\lambda_j:\quad
Y\succeq v_j P+\lambda_j U_j,\quad\lambda_j\ge0\}.
```

Use a common multiplier in the average case. This is the POVM linear objective dual by maximizing the Lagrangian over positive effects. Strict feasibility follows by mixing a small amount of uniform noise into the ideal POVM for $`\epsilon>0`$. At zero error ideal effects are forced. Evaluate

```math
L_\delta=\max_{s\in S}\ \sum_{\rm settings}\ \max_{v\in V}(2H(v)-\|v\|^2).
```

Then $`L_\delta\le W\le L_\delta+8\delta+2d\delta^2`$. For each setting the state error is at most $`4\delta`$ by trace-norm contraction into classical one-norm and the difference of squares. The second error follows by rounding the maximizing probability vector and completing the square.

Even the support evaluations can be replaced by finite expressions. The ideal measurement implies $`\epsilon\sum\lambda_j\le H\le1`$ at the minimum, and $`0\preceq Y`$ has trace at most $`1+1/\epsilon`$. Round the independent real coordinates of the Hermitian matrix and nonnegative multipliers on enclosing grids to error $`\eta`$, maintaining shared multipliers. For every trial add $`I`$ times the positive part of the largest eigenvalue of $`v_jP+\lambda_jU_j-Y`$ over $`j`$ to $`Y`$ before evaluation. Taking the minimum gives an upper approximation to $`H`$ within $`(2d^2+3d)\eta`$ by applying this repair to the rounded optimizer (matrix norm error at most $`2d\eta`$). Subtract four times this tolerance from the computed $`L_\delta`$ for a lower bound and add the displayed net errors for an upper bound. Thus shrinking both meshes gives a two-sided exact limit using finite scalar and Hermitian eigenvalue operations. This does not establish the proposed analytic optimizers in all remaining regimes.

## Context and sources

Moreno et al., Supplemental II, propose attacks and give evidence of optimality. I use their targets and exhibit a strict gap for their real state (S.47) even before restricting the tests. I found no earlier Commons solution. The proof uses a tangent majorant and a reduction to one local state.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6206) · [arXiv 2606.20396](https://arxiv.org/abs/2606.20396)
