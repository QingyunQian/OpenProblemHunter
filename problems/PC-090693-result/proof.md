# Conditional subpower separation of two magnetic-response gaps

Both critical separation questions. I use the thermal and critical estimates stated in recent Hexagon preprints as explicit mathematical inputs. The conclusion is a subpower lower bound, short of constant separation.

**Conditional theorem.** Assume Theorem 14.4 of [hexagon:2612.02399v1](https://hexagonmath.org/pdf/2612.02399v1) and Lemma 4.1 and Theorem 1.1 of [hexagon:2612.03280v1](https://hexagonmath.org/pdf/2612.03280v1). These are hypotheses from unrefereed preprints. Write $`t=\beta_c-\beta`$. For each $`\varepsilon>0`$, both $`\chi_2\chi_6/\chi_4^2-4`$ and $`\pi^2/12-\theta^2(-\chi_4)/(6\chi_2)`$ divided by $`t^\varepsilon`$ tend to infinity. A uniform conditional block variance estimate also gives a sufficient one-scale condition for both strict critical inequalities.

## Inputs and scale

Use $`Q_R=[-R,R]^3\cap\mathbb Z^3`$, $`G_c`$ the critical spin pair and $`A_R=R^{-3}\sum_{Q_R}G_c`$. Set $`U_R=R^3 A_R`$ and $`s_R=R^3\sqrt{A_R}`$. Constants can change between inequalities. I use the following specific recent inputs.

* [Construction of the three-dimensional Ising conformal field theory](https://hexagonmath.org/pdf/2612.02399v1), Theorem 14.4, gives the critical central plus-boundary mean at most $`C\sqrt{A_R}`$ in $`Q_R`$. This upper bound carries down to smaller couplings by Griffiths monotonicity.
* [Goel, Thermal Critical Exponents and Hyperscaling Proved for 3D Ising Magnets](https://hexagonmath.org/pdf/2612.03280v1), (1.3)–(1.5), Lemma 4.1 and Theorem 1.1. In particular $`A_r/A_R`$ for $`r\le R`$ lies between $`c(R/r)^{p_-}`$ and $`C(R/r)^{p_+}`$ for $`0<p_-<p_+<2`$, and $`A_R=R^{-2\Delta+o(1)}`$. For any sufficiently small fixed $`\alpha>0`$, $`R=\lfloor t^{-\nu+\alpha}\rfloor`$ gives $`G_\beta(z)\ge c A_{1\vee|z|_\infty}`$ up to distance $`2R`$. With $`y_h=3-\Delta`$ one has

```math
\chi=\chi_2=t^{-\nu(3-2\Delta)+o(1)},\qquad
 D=-\chi_4=t^{-\nu(4y_h-3)+o(1)}.
```

So $`a_6=\sqrt{2\chi/D}=t^{\nu y_h+o(1)}`$, and $`a_6 s_R\to0`$. Only this final smallness, the pair floor and the two-sided scale comparisons enter the block estimate.
* I use [Ding, Song and Sun](https://arxiv.org/abs/2107.09243), Corollary 1.3, to dominate every mixed-field covariance in a block by its free zero-field counterpart, hence by the bulk critical pair.

## Uniform conditional fluctuation

Condition on **any** exterior spins of a block $`Q_R`$ and write $`M`$ for its spin sum. For any real uniform interior field $`h`$, summing the covariance bound gives $`\operatorname{Var}_h M\le C s_R^2`$. This holds after every further real tilt, hence integration of the second derivative of the log partition function yields a centered sub-Gaussian bound with variance parameter $`Cs_R^2`$. In particular the absolute centered moments of orders three and four are bounded by $`C_j s_R^j`$.

At zero interior field take the core $`Q_r`$ with $`r=\lfloor\lambda R\rfloor`$ for a small fixed $`\lambda`$, and let $`X`$ be its average spin. Under the infinite zero-field law, the pair floor gives $`\mathbb E X^2\ge c A_r`$. The same covariance domination and tilt argument on the core observable gives $`\mathbb E X^4\le C A_r^2`$ (first use finite free exhaustion). Thus $`\mathbb E|X|\ge c'\sqrt{A_r}`$ by interpolation. The bulk mean is zero.

Both the arbitrary conditional law and the bulk restriction are stochastically between the block laws with all minus and all plus boundary. In a monotone coupling to the plus law the mean absolute difference of core averages equals the difference of their means. The latter is at most $`C\sqrt{A_R}`$ since every core site has room for an inner centered cube of radius $`\lfloor R/2\rfloor`$. By the triangle inequality, the conditional expectation of $`|X|`$ differs from its bulk value by at most $`2C\sqrt{A_R}`$, and the conditional absolute mean $`|\mathbb E X|`$ is also $`O(\sqrt{A_R})`$. Choose $`\lambda`$ once sufficiently small by the lower scale comparison. Then the conditional variance of $`X`$ is at least $`c'' A_r`$. FKG gives nonnegative covariances even in mixed fields, so

```math
\operatorname{Var}_0 M\ \ge\ |Q_r|^2 \operatorname{Var}_0 X\ \ge\ c_0 s_R^2.
```

The derivative of this variance in the real field is the third centered moment. Consequently for $`|h|s_R\le c_1`$ the variance is at least $`c_0 s_R^2/2`$, uniformly in the exterior.

If $`M'`$ is a conditionally independent copy, Taylor's cosine bound gives

```math
1-|\mathbb E_h e^{iuM}|^2
 \ge u^2\operatorname{Var}_h M-\tfrac1{24}u^4\mathbb E_h(M-M')^4
 \ge c_2 u^2s_R^2
```

for $`|u|s_R,|h|s_R\le c_3`$. This estimate needs the centered fourth moment of the whole block, even though the lower bound came from a smaller core.

## Amplification in the pressure

For each fixed subcritical temperature sufficiently near criticality and then a large free cube $`\Lambda`$, pack translated interior blocks with one lattice layer of separation. There are at least $`c|\Lambda|/R^3`$ of them. Condition on their complement at real field $`ax`$. Their sums are conditionally independent. Take absolute values after conditioning. Uniformly for $`|x|\le1`$, $`0<a\le a_6`$,

```math
{1\over|\Lambda|}\log{Z_\Lambda(ax)\over|Z_\Lambda(ax+i\pi a)|}
 \ \ge\ c_4 a^2 U_R .
```

This improves the scale of the imaginary-shift slack by the divergent factor $`U_R`$ over a site estimate.

Use Yu's positive-kernel decomposition (11) linked below. In its notation $`S_2=\chi/2,\ S_4=D/12,\ S_6=\chi_6/240`$ in the infinite-volume limit. Both kernels have strictly positive integrals over $`[-1,1]`$, and their remaining zero terms are nonnegative at the respective scales. Thus

```math
a^6 S_6-\tfrac45 a^4 S_4+\tfrac2{15}a^2 S_2\ge c a^2 U_R\quad(a=a_6),
```


```math
a^2 S_2/3-a^4 S_4\ge c a^2 U_R\quad(a=2\theta/\pi).
```

One can first take the second scale strictly below $`2\theta/\pi`$, pass to the thermodynamic limit by the zero convergence and derivative results used in #4769 ([Jiang and Newman](https://arxiv.org/abs/2210.03602)), then increase to the endpoint. The scale satisfies $`2\theta/\pi\le a_6`$ by the unstrengthened inequality. The sixth-order test permits any positive scale.

Divide both inequalities by $`a^2\chi`$. Their left sides become respectively

```math
{1\over60}\left({\chi\chi_6\over D^2}-4\right),
 \qquad {2\over\pi^2}\left({\pi^2\over12}-{\theta^2 D\over6\chi}\right).
```

Both gaps therefore dominate a positive constant times $`U_R/\chi=t^{\alpha(3-2\Delta)+o(1)}`$. For each requested $`\varepsilon`$ choose a fixed positive $`\alpha`$ giving a strictly smaller exponent. This proves the assertion with the thermodynamic limit first.

## Remaining scale issue

It would suffice to have radii tending to infinity with the pair floor through $`2R`$, $`U_R\gtrsim\chi`$ and $`a_6s_R`$ bounded. A fixed reduction of those radii then meets the required smallness with a constant loss in $`U_R`$. Exponents alone do not give these uniform comparisons.

## Context and sources

I use [Huai-Ming Yu, #4769](https://github.com/OpenRSI-Foundation/physics-commons/issues/4769), specifically [equations (3), (11), (12) and the positive kernels](https://github.com/hmyuuu/OP/blob/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/Ising3D-Track1-chi6-leeyang/proof.md). The new step replaces independent single-site damping by uniform damping from nearly critical blocks under arbitrary exterior spins. It uses Ding–Song–Sun and the critical and thermal inputs specified below.

[Proposal #4793](https://github.com/OpenRSI-Foundation/physics-commons/issues/4793) · [arXiv 2107.09243](https://arxiv.org/abs/2107.09243) · [arXiv 2210.03602](https://arxiv.org/abs/2210.03602) · [Source 3](https://hexagonmath.org/pdf/2612.02399v1) · [Source 4](https://hexagonmath.org/pdf/2612.03280v1)
