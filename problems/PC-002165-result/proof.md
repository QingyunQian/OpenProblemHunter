# Exact transverse beta-binomial weights in a polarized Haldane-Shastry ring and the first-harmonic identity

All finite lengths and real times. The zero-polarization identity has prior work under another problem number. The new result concerns transverse coherences at arbitrary polarization, including multicolor exchange, via a different proof by algebraic deformation.

For a product diagonal spin state with probabilities $`p_a,p_b`$, let $`\delta=p_a-p_b`$. The normalized transverse correlation for $`|a\rangle\langle b|`$ at the first momentum has weights $`p_a(1+\delta)_j(1-\delta)_{L-1-j}/[j!(L-1-j)! L]`$ on the equally spaced frequencies. Here parentheses denote rising factorials. The tracial spin formula follows by rotation. The Euler-scale weight converges to a beta distribution and collapses to an edge under full polarization.

## The result

Put $`n=L,\ z_x=\exp(-2\pi i x/n)`$ and let $`X=|a\rangle\langle b|`$ for distinct colors. In a stationary product state of identical diagonal density matrices $`R`$ with entries $`p_c`$, set $`X_q=\sum_x z_x X_x`$. Use the swap Hamiltonian with the normalization below. Then for $`d_j=j-(n-1)/2`$ and $`\alpha=2J(\pi/n)^2`$,

```math
\frac1n\langle X_q(t)X_q^\dagger\rangle=
\frac{p_a}{n}\sum_{j=0}^{n-1} e^{it\alpha d_j}
\prod_{l\ne j}\left(1+\frac{p_a-p_b}{j-l}\right). \tag{1}
```

This is also a positive-measure identity. The product is $`(1+\delta)_j(1-\delta)_{n-1-j}/[j!(n-1-j)!]`$. Dividing by $`n`$ gives exactly the beta-binomial law for $`n-1`$ trials with parameters $`1+\delta,1-\delta`$. Indeed mix a binomial with a beta density and integrate. Hence $`j/(n-1)`$ tends in law to that beta random variable, by conditional concentration, with endpoint masses by continuity at $`\delta=\pm1`$. At $`t=n s`$ the limiting phase is $`\exp[2iJ\pi^2 s(x-1/2)]`$.

For two colors at infinite temperature $`p_a=p_b=1/2`$, spin rotation symmetry gives the $`S^z`$ autocorrelation as half the $`S^+S^-`$ one. Since $`e(k_j)-e(k_j+q)=-\alpha d_j`$, symmetry of the frequency list gives precisely the question's cosine sum. It suffices to prove (1).

## 1. Coordinates and exchange

Give the particles labels $`1,\ldots,n`$. Use the auxiliary space of functions on all $`n!`$ assignments of distinct roots to the labels. Write $`x_i`$ for the assigned root and $`K_{ij}`$ for interchange of assignments. Work in the subspace symmetric under simultaneous exchange of labels and color slots. Evaluation on one ordered configuration, with the scalar norm factor, identifies this space with the original spin tensor product. In particular a coordinate swap on a symmetric vector acts as a color swap at the corresponding sites. Set

```math
h_{ij}=-x_i x_j/(x_i-x_j)^2,\quad f_{ij}=x_j/(x_i-x_j),\quad
 H_0=\sum_{i<j}h_{ij}K_{ij},\quad D_i=\sum_{j\ne i}f_{ij} K_{ij}.
```

Since $`h=1/(4\sin^2)`$ and the spin swap is $`2\mathbf S_i\cdot\mathbf S_j+1/2`$, the physical Hamiltonian is $`\alpha H_0`$ up to a scalar. The physical probe is $`\sum_i x_i X_i`$. On the full auxiliary space

```math
[H_0,x_i]=x_i D_i,\qquad [H_0,D_i]=0.
```

For the latter, disjoint swaps commute, equal swaps contribute $`\sum_{j\ne i} h_{ij}(f_{ji}-f_{ij})=0`$ by reflection, and the two three-cycle coefficients vanish by

```math
h_{ij}(f_{jk}-f_{ik})+h_{jk}(f_{ik}-f_{ij})=0
```

and its version with $`j,k`$ interchanged. Thus the $`k`$th commutator with $`H_0`$ replaces $`x_i`$ by $`x_iD_i^k`$. These identities require no approximation in time.

## 2. Why we may separate the radii

In the moment trace insert the symmetrizer $`n!^{-1}\sum_\tau K_\tau P_\tau`$ on the right, with both actions on functions by permuting arguments in the same order. The factor $`1/n`$ in the correlation cancels the choice of the probe label $`i`$ by symmetry. For fixed $`i`$ the trace is a sum over $`\tau,j`$ of

```math
\frac1{n!}\operatorname{Tr}_{\rm coord}(x_i D_i^k x_j^{-1}K_\tau)
\operatorname{Tr}_{\rm spin}(R^{\otimes n} X_i X_j^\dagger P_\tau).\tag{2}
```

The spin factor vanishes unless $`j`$ belongs to the cycle of $`i`$, as a single off-diagonal insertion on a cycle has zero trace.

Deform the roots to arbitrary distinct nonzero values and replace $`D_i`$ in (2) by

```math
\mathscr D_i=-(n-1)/2+\sum_{l\ne i}\frac{x_l}{x_i-x_l}(K_{il}-1).
```

On the roots this agrees exactly since $`\sum f_{il}=-(n-1)/2`$. For every contributing pair in (2) the deformed coordinate trace is constant. Here are both regularity steps.

* There are no poles on collisions. The divided differences preserve polynomials and are linear over the symmetric coefficient ring. More explicitly, form the algebra of ordered roots of a generic monic polynomial, adjoining one root at a time by a monic equation and dividing the remaining polynomial by its linear factor. This is free of rank $`n!`$ over the coefficient ring. It is the polynomial ring in the ordered roots with the elementary symmetric functions identified with the coefficients, as follows by multiplying the factors back. Permutations preserve the defining relations. After inverting the constant coefficient $`x_j^{-1}`$ is available as well. Matrix traces in the resulting free module are polynomial in coefficients and inverse constant term. For distinct roots this is exactly the assignment trace by evaluation.
* Let just one root tend to zero with the others fixed and distinct. All entries of $`\mathscr D_i`$ stay bounded. In a row walk from assignment $`x`$ to $`y`$ the ratio in (2) is $`x_i/y_j`$. If the vanishing root starts at $`i`$, it cancels a small denominator. Otherwise a small denominator requires that root to move. Indeed $`y`$ is $`x`$ permuted by $`\tau^{-1}`$, so if $`j`$ is fixed in its cycle with $`i`$ then $`j=i`$. Moving the small root for the first time requires a swap from the center $`i`$ to its current location, supplying its small value in the numerator. This cancels the pole even termwise.

Thus after pullback to root variables the only possible denominator, a power of their product, cancels. The trace is homogeneous of degree zero, proving constancy. Only traces were deformed. The commutator equations were used at the physical roots.

## 3. Limiting walks and the transverse factor

Choose values $`t^r`$, ranks $`r=1,\ldots,n`$, and send $`t`$ to positive infinity. The diagonal entry at center rank $`r`$ tends to $`b_r=(n-1)/2+1-r`$. A swap to a higher rank contributes $`-1`$ in the limit, and a swap down from $`r`$ to $`s`$ contributes asymptotically $`t^{s-r}`$. Suppress diagonal stays and denote the successive center ranks by $`r_0,\ldots,r_m`$.

A term including the endpoint factor has power

```math
r_0-\operatorname{rank}(y_j)-\sum_{l=1}^m(r_{l-1}-r_l)_+.
```

The lowest visited rank is no higher than the rank at $`y_j`$ since $`j`$ is in the center cycle. Thus the power is nonpositive. Equality requires a strictly decreasing segment followed by a strictly increasing segment, either possibly empty, with the minimum at $`y_j`$.

**No repeated rank can contribute.** Name positions by their original ranks. Consider the first ascending revisit to a descending rank $`r_l`$ before the valley. If the valley index is $`h`$, the value $`r_l`$ was left at position $`r_{l+1}`$. On retrieving it, the positions $`r_{l+1},\ldots,r_h`$ together with any fresh positions visited after the valley and before the revisit now hold precisely their own set of ranks. This follows by following the displaced value at each swap. All these ranks are below $`r_l`$, so no later ascending step touches this set. It contains the minimum but excludes the center. This contradicts the cycle condition.

For distinct ranks denote their original positions by $`v_0=i,v_1,\ldots,v_m`$. At the end position $`v_0`$ holds rank $`r_m`$ and $`v_l`$ holds $`r_{l-1}`$ for $`l>0`$. Hence the closing permutation in (2) advances around this list. For valley index $`h`$, the insertion $`j`$ is $`v_{h+1}`$ cyclically. In the color trace the outgoing indices at $`v_0,\ldots,v_h`$ must be $`a`$, and at the remaining positions $`b`$. At $`v_0`$ the matrix switches from $`b`$ to $`a`$, at $`j`$ it switches back. For $`h=m`$ the two insertions combine into $`|a\rangle\langle a|`$. The factor is consequently $`p_a^{h+1}p_b^{m-h}`$. Other slots contribute one.

## 4. Resolvent summation

Use the generating series $`\sum_{k\ge0}M_k/w^{k+1}`$ for the commutator moments. All possible diagonal stays on a visited set $`S`$ contribute $`\prod_{r\in S}(w-b_r)^{-1}`$. Of the $`m=|S|-1`$ ranks above the minimum choose any $`h`$ to precede it, with order then forced. Each increasing swap supplies a minus sign. Summing over these choices gives exactly $`p_a(p_a-p_b)^m`$. In the assignment average, the required starting rank has probability $`1/n`$ and every subsequent specified rank has a unique location. The closing permutation and the minimum insertion are unique. The series is therefore

```math
\frac{p_a}{n}\sum_{\emptyset\ne S}\delta^{|S|-1}\prod_{r\in S}\frac1{w-b_r}
=\frac{p_a}{n\delta}\left[\prod_r\left(1+\frac{\delta}{w-b_r}\right)-1\right].
```

Use continuity at zero. Taking residues on the same equally spaced list written in increasing order gives (1) by the entire time series in finite dimension.

The checks below include rational deformations, direct spin commutators and the asymmetric weights, including their fully polarized orientation.

## Context and sources

Priority for the requested tracial formula goes to Feng-Yuan Kuang in [#6485, PC-10574](https://github.com/OpenRSI-Foundation/physics-commons/issues/6485) and [its v1 proof](https://github.com/fykuang02/PC-10574/tree/v1), which also treats polarized longitudinal spins. The present extension uses a noncommuting transverse probe, for which the weights cease to be uniform. I use the exchange-operator framework associated with Polychronakos and the question of Bulchandani and Ha.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2165) · [arXiv 2407.08727](https://arxiv.org/abs/2407.08727) · [arXiv hep-th/9202057](https://arxiv.org/abs/hep-th/9202057)
