# PC-2543 | The variance multiplier for an arbitrary compact connected twist group

Write $`V`$ for the defining complex representation of $`G`$, $`\chi`$ for its character, and use the Haar-induced relation measure specified in the [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2543). With multiplicities as in that question, the answer is

```math
 \lim_{L\to\infty}\lim_{g\to\infty}\Sigma_g^2(L)
 = \Sigma_{\rm GOE}^2(f)\int_G(\Re\chi)^2\,da
 = \frac{\Sigma_{\rm GOE}^2(f)}{2}
 \big(\dim\operatorname{End}_G V + \dim(V\otimes V)^G\big).
```

Here $`\widehat f(u)=(2\pi)^{-1}\int f(y)e^{-iuy}dy`$ and $`\Sigma_{\rm GOE}^2(f)=2\int_{\mathbb R}|u||\widehat f(u)|^2du`$. For complex tests take variance with conjugation. The character identity follows by expanding the square and integrating the characters of $`V\otimes\bar V`$ and $`V^{\otimes2}`$.

This proves the proposed rule for irreducible $`V`$, including self-dual representations of quaternionic type, since self-duality is equivalent to a real character. In general the rule is false. For the scalar circle in $`U(N)`$ the answer is $`N^2`$ times GUE, as is also forced by exact spectral replication. The defining complex representation of $`SO(2)`$ gives twice GOE. This distinction matters when comparing the character calculation in [Naud](https://arxiv.org/pdf/2209.07941) with the formulation using an arbitrary subgroup here.

## 1. A finite-genus length and holonomy formula

Give every compact group Haar mass one. Set $`K=[G,G]`$, a compact connected semisimple group, possibly trivial. The group $`G`$ is the product of $`K`$ and its connected central torus up to a finite kernel. A Haar commutator in $`G`$ thus has the law of one in $`K`$. Write $`q_h`$ for the density on **K** of a product of $`h`$ independent commutators. For $`h\ge2`$,

```math
 q_h(u)=\sum_{\pi\in\widehat K}d_\pi^{1-2h}\chi_\pi(u),\qquad
 \sup_u |q_h(u)-1|\le\sum_{\pi\ne1} d_\pi^{2-2h}=o_{h\to\infty}(1).
```

Indeed the integral of $`\pi([a,b])`$ is $`I/d_\pi^2`$ by averaging conjugates then applying matrix coefficient orthogonality. Multiply the Fourier transforms and invert. The simple-root factors of the Weyl dimension formula alone bound the dimension below by $`\prod_i(1+m_i)`$ for the nonnegative highest-weight coordinates $`m_i`$ on the simply connected cover. All other factors are at least one. This gives absolute uniform convergence starting at $`h=2`$, and dominated convergence uses the absence of nontrivial one-dimensional representations of $`K`$.

For $`k=1,2`$ and $`g\ge k+2`$, define

```math
 M_{g,k}(F)=\int_{G^{2k}} F(a_1,\ldots,a_k)
 \frac{q_{g-k}((\prod_{i=1}^k[a_i,b_i])^{-1})}{q_g(1)}
 \prod_i da_i\,db_i .
```

This is exact for the first $`k`$ handle holonomies. To see the conditioning precisely, restrict the full surface relator to a shrinking identity ball in $`K`$, integrate out the remaining handles and divide by the probability of this event. Continuity gives the formula. This avoids imposing a delta density in unused central directions and works without simple connectedness. For conjugacy-invariant observables the quotient by simultaneous conjugation changes no average. We use the full relation ensemble from the problem.

For ordered, unoriented, distinct simple primitive curves with **connected joint complement**, and for a function $`F_x`$ of their holonomies invariant under independent conjugation and inversion, we obtain

```math
 \mathbb E \sum_{\boldsymbol\gamma} F_{\boldsymbol\ell}(\rho(\gamma_1),\ldots,\rho(\gamma_k))
 =
 \frac{1}{2^k}\int_{(0,\infty)^k}
 M_{g,k}(F_x)\,
 \frac{V_{g-k,2k}(x_1,x_1,\ldots,x_k,x_k)}{V_{g,0}}\prod_i x_i\,dx_i .
```

Here the curves are disjoint. Cutting identifies the ordered system with the first $`k`$ handle curves by a change of marking. Invariance makes the internal integral constant along this orbit at fixed lengths. Apply the ordinary Mirzakhani integration formula to that scalar function, using the conventions of [Rudnick, (2.4)–(2.5)](https://arxiv.org/pdf/2202.06379). For oriented loops one can instead sum both orientations and use the corresponding signed powers in $`F`$. Products of traces on repeated traversals of the same primitive use a single variable. More generally on any marked tuple orbit the joint formula is ordinary orbit integration with its integrand replaced by the average on that representative tuple of words in the surface generators, by the same invariance and Fubini argument. No simultaneous diagonalization is involved.

## 2. Reduction at fixed window

By the unitary Selberg formula ([Naud, Theorem 2.2](https://arxiv.org/pdf/2209.07941), or the automorphic kernel with the unitary matrix inserted), the identity term is deterministic. The remaining statistic sums over unoriented primitives with summand

```math
 W_L(x,a)=\frac{2x}{L}\sum_{m\ge1}
 \frac{\widehat f(mx/L)\cos(\tau mx)}{\sinh(mx/2)}\Re\chi(a^m).
```

The factor two pairs a conjugacy class with its inverse. In particular a trivial line gives $`2H_L`$ in Rudnick's notation. This agrees with the oriented convention of [Marklof–Monk, §7](https://arxiv.org/pdf/2407.10778).

At fixed $`L`$ the absolute envelope is supported in $`0<x\le R`$ for fixed $`R`$ and is $`O_{L,N,f}(1+|\log x|)`$ there, by summing $`1/m`$. We detail which geometric estimates are needed.

* In either moment, terms involving a nonsimple primitive or an intersecting pair contribute $`o_g(1)`$ by [Rudnick, §6, in particular Propositions 6.2–6.3](https://arxiv.org/pdf/2202.06379). These are absolute majorizations. Equivalently choose an even nonnegative smooth Fourier cutoff equal to one on all required frequencies, with a new positive center so small the cosine is at least $`1/2`$ on its full rescaled support. A constant times the corresponding positive scalar summand dominates the absolute envelope term by term. The nonsimple diagonal is bounded by the expected nonsimple count since those lengths are bounded below.
* Simple systems with disconnected complement give $`o_g(1)`$ even when neither curve separates alone. For clarity, cut along the $`k\le2`$ distinct components. For each dual graph with $`s\ge2`$ vertices of genera $`h_i`$ and valences $`n_i`$, ordinary integration bounds the contribution by a fixed constant times $`\prod_i V_{h_i,n_i}/V_{g,0}`$. Boundary lengths are bounded, the bounded-length volume comparison is uniform, and each $`x\,dx`$ integrates up to two logarithms at zero. The finitely many graph shapes have bounded symmetry factors. Put $`a_i=2h_i-3+n_i\ge0`$. Their sum is $`2g-2-s`$. By the fixed-boundary-count volume asymptotic ([Wright, Theorem 10.1](https://websites.umich.edu/~alexmw/MirzakhaniSurvey.pdf)) and adjustment for small stable types, this ratio is at most $`C\prod_i a_i!/(2g-3)!`$, since some $`h_i`$ is of order $`g`$. The sum of $`\prod a_i!`$ for fixed total $`D`$ is $`O_s(D!)`$ by iterating $`\sum_{j=0}^D\binom Dj^{-1}=O(1)`$. This proves the assertion.

On the remaining orbits, the length measures tend to products of

```math
 d\nu(x)=\frac{x}{2}\left(\frac{\sinh(x/2)}{x/2}\right)^2 dx
```

by the fixed-length volume estimates in Rudnick, §2. The handle densities tend uniformly to one. The same integrable envelope justifies both limits. Thus the distinct-primitive part of the second moment cancels the squared mean, even if $`V`$ contains invariant vectors. The full inner variance limit is

```math
 \int_0^\infty\int_G |W_L(x,a)|^2\,da\,d\nu(x).
```

## 3. Shrinking window

In this last expression the part of $`W_L`$ from $`m\ge2`$ has squared norm $`O(L^{-2})`$. Indeed, after multiplying by $`L`$, the bound on $`0<x<1`$ is $`C(1+|\log x|)`$ by splitting at $`m=1/x`$ and summing the exponential tail. For $`x\ge1`$ the bound is $`Cx e^{-x}`$, square integrable against $`\nu`$. The $`m=1`$ term has squared norm

```math
 8\int_0^\infty u|\widehat f(u)|^2\cos^2(\tau Lu)\,du
 \int_G(\Re\chi)^2 da.
```

It stays bounded, so the cross term vanishes. Since $`\tau>0`$, the oscillatory part tends to zero, giving the formula claimed. All genus limits preceded the window limit.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [redacted original session record](trace/session_trajectory_redacted.jsonl) and [research summary](trace/log.md).
