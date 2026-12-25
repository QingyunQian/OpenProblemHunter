# Multiscale qutrit exclusion forces vanishing ontic-overlap ratios at every anchor

The arbitrary pure-state qutrit model with projective measurements, without assumptions on dynamics or preparation independence.

For every fixed pure qutrit anchor, a single model-independent sequence of finite layers forces the sum of the layer-average overlap ratios to be at most 34. Thus the infimum is zero even with one state fixed. The first $`L`$ layers force some ratio to be at most $`34/L`$.

## A common-anchor budget

Fix a unit vector $`e`$ and a finite set of pure states $`v_i`$. Suppose every triple $`(e,v_i,v_j)`$ with $`i\ne j`$ has a three-outcome rank-one projective measurement with a different impossible outcome for each state. The measurement may depend on the pair. Use the sum of the finitely many preparation measures as dominating measure and denote their densities by $`f_0,f_i`$. A zero Born probability forces the corresponding nonnegative response to vanish almost everywhere with respect to that preparation. Thus the region where all three densities are positive is null, since the three responses for this one measurement sum to one. Up to finitely many null sets, at most one $`f_i`$ can be positive where $`f_0>0`$. Integrating gives

```math
\sum_i \omega_C(e,v_i)=\int\sum_i\min(f_0,f_i)\le 1.
```

This argument does not require an ontic density chosen simultaneously for uncountably many preparations.

## The unequal-overlap criterion

Write $`x=|\langle e,v\rangle|^2`$, $`y=|\langle e,w\rangle|^2`$ with $`x,y>0`$ and $`x+y<1`$. A sufficient condition for the required exclusion is

```math
|\langle v,w\rangle|\le \sqrt{(1-x)(1-y)}-\sqrt{xy}.
```

For completeness, rephase to make both overlaps with the anchor positive. In a prospective exclusion basis put

```math
e=(0,\sqrt u,\sqrt{1-u}),\quad
v=(\sqrt{1-x/u},\sqrt{x/u},0),\quad
w=(e^{i\theta}\sqrt{1-y/(1-u)},0,\sqrt{y/(1-u)}).
```

As $`x\le u\le1-y`$, the squared modulus of the last inner product is

```math
(1-x)(1-y)+xy-x(1-y)\frac{1-u}{u}-y(1-x)\frac{u}{1-u}.
```

It vanishes at the endpoints. The geometric-mean inequality gives the square of the stated threshold as the maximum, attained at $`u/(1-u)=\sqrt{x(1-y)/(y(1-x))}`$, between the endpoint odds. Continuity and the phase match the entire Gram matrix. The resulting isometry of the spans extends to a unitary in dimension three, proving the claim even in a singular Gram case.

## Packing many scales at once

Use the two-complex-dimensional space perpendicular to $`e`$. In layer $`m=1,2,\ldots`$ take

```math
N_m=4^m,\qquad t_m=2^{-m}/4,\qquad x_m=t_m^2/(1+t_m^2)=1/(1+16\cdot4^m).
```

For each chosen unit ray representative $`u`$ in that complement use $`v=\sqrt{x_m}\,e+\sqrt{1-x_m}\,u`$. Choose rays successively, in increasing layer order. Against every earlier ray $`u'`$ from layer $`j\le m`$ require

```math
1-|\langle u,u'\rangle|^2>4t_mt_j .
```

For a uniform complex two-dimensional unit vector the squared overlap with a fixed one is uniform on $`[0,1]`$, by normalizing two independent complex Gaussians whose squared moduli are independent standard exponentials. Thus the whole forbidden set at each insertion has normalized area at most

```math
\sum_{j=1}^m 4^j\,4t_mt_j=\tfrac14\sum_{j=1}^m2^{j-m}<\tfrac12 .
```

This proves existence at every finite step, independently of the ontological model. A deterministic version takes the first admissible ray in a fixed enumeration of a countable dense set with rational real and imaginary coordinates before normalization. The strict inequalities can be checked by rational arithmetic.

For any two chosen rays, $`\sqrt{1-4t_mt_j}\le1-2t_mt_j`$. The triangle inequality now gives

```math
|\langle v,v'\rangle|\le\sqrt{x_mx_j}+\sqrt{(1-x_m)(1-x_j)}(1-2t_mt_j)
=\sqrt{(1-x_m)(1-x_j)}-\sqrt{x_mx_j}.
```

In particular all triples with the anchor meet the criterion, including pairs within one layer. Equal-scale packing alone would give only a constant budget of quantum overlap. The geometric series across earlier layers is the essential feature.

## Summability and conclusion

Let $`a_m`$ be the arithmetic mean over layer $`m`$ of $`\omega_C(e,v)/(1-\sqrt{1-x_m})`$. The common-anchor budget for the first $`L`$ layers yields

```math
1\ge\sum_{m=1}^L N_m(1-\sqrt{1-x_m})a_m
\ge\sum_{m=1}^L\frac{4^m}{2(1+16\cdot4^m)}a_m
\ge \frac1{34}\sum_{m=1}^L a_m .
```

Taking the monotone limit proves summability and in particular $`a_m\to0`$. Each layer has at least one pair doing as well as its average. This holds for every anchor, with no variation of dimension and no constraints on how the distinct projective measurements are represented at the hidden level.

## Operational qualification

For a finite family with imperfect exclusions, let $`\epsilon_{ij}`$ be the sum of the three probabilities of the nominally excluded outcomes. Integrating the minimum of the three densities against the sum of the responses bounds the triple overlap by $`\epsilon_{ij}`$. At a point the sum of the pair minima is at most $`f_0`$ plus the sum of triple minima, by retaining the largest pair minimum and pairing each other one with that largest one. Hence $`1+\sum_{i<j}\epsilon_{ij}`$ replaces 1 in the finite budget. This explains why the asymptotic construction alone is not a noise-tolerant experiment at fixed error per test.

## Context and sources

I use Branciard's common-anchor overlap budget and the three-state projective exclusion test, proving both here. The new step is a packing on the projective line with many different anchor overlaps. The cross-layer exclusion area scales as the geometric mean, which permits constant quantum weight per layer in fixed dimension three.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8811) · [arXiv 1407.3005](https://arxiv.org/abs/1407.3005) · [arXiv 1412.6213](https://arxiv.org/abs/1412.6213) · [arXiv 1609.01558](https://arxiv.org/abs/1609.01558) · [arXiv 2612.34376](https://arxiv.org/abs/2612.34376)
