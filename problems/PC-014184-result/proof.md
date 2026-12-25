# A conditional velocity-cap criterion for saddle and pole ordering in quasiparticle ladders

Sufficient assumptions for a symmetrizable velocity ladder. Whether sharp quasiparticles alone guarantee the ordering in the named microscopic systems remains open.

Uniform loss dominance in a fixed cap of fastest velocities gives $`|p_s|<|p_1|`$ under the stated spectral hypotheses. An extension below allows unbounded diagonal loss. Neither family in the question is verified. The reversed ordering uses a two-velocity effective ladder tuned to $`b=T`$ with no microscopic realization. It gives no counterexample in the target class.

## Exact sign test

Use $`k_B=\hbar=1`$, $`q=|p_x|`$ and $`f(q)=\lambda_L(iq)`$. Assume a differentiable convex leading branch through the first pole $`q_1`$, with $`f(0)>0`$. The selected saddle minimizes $`f(q)/q`$ on the continued branch, taking the first minimizer in a tie. The sign of its derivative is the sign of

```math
S(q)=q f'(q)-f(q)=-f(0)+\int_0^q s\,df'(s).
```

This is nondecreasing, including for nonsmooth convex curvature measures. Consequently $`S(q_1)\ge0`$ puts the first minimum at or before the pole. Strict negativity puts it beyond if the branch continues to a minimum. At a simple pole the equivalent slope threshold is $`2\pi T/q_1`$. The pole location by itself supplies no derivative estimate.

## A criterion on the collision operator

On a fixed Hilbert space after rescaling the Fermi surface coordinates, suppose the leading rate is the top of

```math
qV+\gamma(T) C_T,\quad C_T=K_T-D_T,\quad 0<\gamma=o(T),\quad\|C_T\|\le M.
```

Here $`V`$ is the bounded velocity multiplier with positive essential supremum $`v`$, $`D_T`$ is local rail loss and $`K_T`$ the gain. Assume self-adjointness in this representation, a simple isolated top at the pole and the branch conditions above. The top as a supremum of affine functions is convex. Let $`P`$ project on $`V>v-\delta`$ with fixed $`\delta>0`$. Require $`P C_T P\le -cP`$ uniformly for some $`c>0`$. This is a restricted quadratic-form test on rungs and rails, without continuation to the saddle.

Indeed $`|f(q)-qv|\le M\gamma`$ so $`q_1\sim2\pi T/v`$. For the normalized top eigenvector $`w`$ at the pole,

```math
\|(1-P)w\|^2\le (v-\langle V\rangle_w)/\delta\le 2M\gamma/(\delta q_1)=o(1).
```

The variational derivative now gives

```math
S(q_1)=-\gamma\langle C_T\rangle_w\ge\gamma(c-o(1)).
```

Any differentiable rate error with magnitude plus $`q`$ times slope error $`o(\gamma)`$ uniformly near $`2\pi T/v`$ preserves the sign at the shifted pole if convexity and pole selection persist. The same localization proof applies throughout that neighborhood.

In particular let $`D_T\ge 2cI`$ and suppose $`K_T`$ converges in norm to a compact operator with $`\mathbf1_{V=v}=0`$ as a projection. The cap projections tend strongly to zero as the cap shrinks, hence uniformly on the compact image of the unit ball (finite net argument). One fixed cap gives $`\|PK_TP\|\le c`$ for all sufficiently small $`T`$. This includes norm-convergent square-integrable integral kernels and continuous velocity distributions without a top atom. It requires control after dividing out the vanishing rail width.

## Why sharpness alone is inadequate input to that test

Take two distinct co-propagating patches at speeds $`v\pm b`$, both with loss $`\gamma=T^{3/2}`$ and positive off-diagonal gain $`2\gamma`$. The two zero-momentum eigenvalues are $`\gamma,-3\gamma`$. The simple top and the collision sign are

```math
f(q)=vq-\gamma+\sqrt{b^2 q^2+4\gamma^2},\qquad
S(q)=\gamma-\frac{4\gamma^2}{\sqrt{b^2 q^2+4\gamma^2}}.
```

Thus $`q_s=\sqrt{12}\gamma/b`$. Fixed $`0<b<v`$ gives the safe ordering. With $`b=T`$ instead, $`q_s/q_1\to\infty`$. Each individual patch still has strictly negative diagonal collision term. No fixed cap isolates one patch in that limit. With $`v=1`$ the pole speed $`f(q_1)/q_1`$ strictly exceeds $`f'(q_1)`$ at every sufficiently low nonzero temperature. The difference can shrink to zero with temperature. These are directional examples and require no inversion symmetry. The pole comparison uses the assumed ladder residue and a nonvanishing probe overlap. It illustrates what an argument inferring the ordering solely from small rail widths would have to exclude through extra microscopic identities.

## An unbounded-loss extension and the two applications

A bounded collision operator is not essential if only the loss is unbounded. Keep the convex branch, differentiability, pole and isolated eigenvector assumptions. Take $`D_T\ge0`$ self-adjoint, strongly commuting with $`V`$, and $`K_T`$ self-adjoint of norm at most $`M`$. Require the cap inequality as a form on the loss form domain. For each fixed $`a>0`$ suppose one can find a normalized test vector (possibly temperature dependent) supported at $`V>v-a`$ with expected loss at most $`L_a<\infty`$ uniformly at low temperature.

Then $`q(v-a)-\gamma(M+L_a)\le f(q)\le qv+\gamma M`$. At $`f(q_1)=2\pi T`$ these brackets imply $`q_1/T\to2\pi/v`$ by first fixing $`a<v`$ and then shrinking it. In the normalized top vector at the pole,
```math
 0\le v-\langle V\rangle\le a+\gamma(2M+L_a)/q_1.
```
Thus $`z=\|(1-P)w\|\to0`$. Since the loss has no cross terms and is nonnegative off the cap,
```math
 \langle C_T\rangle_w\le-c(1-z^2)+2Mz+Mz^2 .
```
Differentiation with respect to $`q`$ is a bounded perturbation by $`V`$ at the isolated eigenvalue. Hence the same positive sign for $`S(q_1)`$ follows. This is a sufficient criterion even when no global bound on loss exists.

For the $`1<z<2`$ patch models, [the supplement of arXiv:2202.01845, Eq. (46)](https://arxiv.org/abs/2202.01845) puts the external normal momentum against the identity. A fixed cap then contains the entire space, and strict cap negativity would contradict $`f(0)>0`$. The kernel also has order-one dependence on frequency divided by temperature. This does not meet the small frequency-independent ladder error assumed above. For ordinary Fermi liquids the loss in width units grows with excitation energy in temperature units. This violates the original bounded-operator assumption without a cutoff. The form variant handles that particular difficulty if its other hypotheses hold. Uniform gain control, cap negativity and the continued leading branch have not been derived for that family. Both applications remain outside the demonstrated cases.

## Context and sources

The critical Fermi-surface example and the Gu–Kitaev relation are the starting points. The increment is a uniform cap criterion and a shrinking-velocity-splitting test of its necessity as a precaution. No previous Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14184) · [arXiv 2202.01845](https://arxiv.org/abs/2202.01845) · [arXiv 1812.00120](https://arxiv.org/abs/1812.00120)
