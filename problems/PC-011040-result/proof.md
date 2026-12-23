# A cubic lower bound on the frequency of small consecutive gaps in a fixed box

Positive density of short nearest-neighbor spacings at every scale in each eligible fixed box, without averaging the side lengths.

Let $`F_*(s)`$ be the lower limiting fraction of consecutive unfolded gaps at most $`s`$. I obtain $`\liminf_{s\downarrow0}F_*(s)/s^3\ge1000/6561`$. A positive explicit bound holds at each $`s>0`$. Every subsequential spacing law has a density bounded by one and mean one.

## From pair correlations to a sliding count

The proof applies to any increasing list with unit asymptotic density and Poisson pair correlations in the sense used here. By Weyl's law and the cited theorem these hold for the unfolded list of the problem. Truncate at $`N`$ points. In units of $`1/N`$, the number of ordered distinct-index pairs with signed difference in a fixed bounded interval tends to its length. To pass from an energy cutoff to this statement sandwich by cutoffs $`(1\pm\epsilon)N`$, then send $`\epsilon`$ to zero. Positivity also gives the same convergence against compactly supported continuous tests.

Use the notation $`[f]=N^{-1}\int_{\mathbb R}f(t)dt`$ for integrable functions. Let $`X(t)`$ count the retained points in $`(t,t+l]`$, with $`l=s/3`$. For bounded shifts $`h`$,

```math
[X]=l,\qquad [X(t)X(t+h)]=l^2+(l-|h|)_++o(1).
```

Indeed the overlap lengths are triangular test functions, and the second term counts the diagonal. All estimates below with bounded shifts are uniform by the common Lipschitz constant and bounded pair mass on compact sets.

Write $`I=1_{X>0}`$, $`Y=X-I`$, $`M=[Y]`$ and $`F`$ for the number of consecutive gaps at most $`s`$ divided by $`N`$ in the finite list. Using $`N-1`$ gaps changes no limits. Counting the nonlast points inside a window gives

```math
M\le lF,\qquad [Y^2]=l^2-M+o(1).
```


For $`l\le h\le 2l`$, the two windows are disjoint and their union spans at most $`s`$. Whenever both are occupied, the last point of the first window also has a short successor gap. This point is additional to all its nonlast points, so

```math
[I(t)I(t+h)]\le lF-M.
```

Expanding the product $`XX'`$ where primes denote translates, the removed cross terms cost at most $`2M+[II']\le M+lF`$. Therefore

```math
[YY']\ge l^2-M-lF+o(1),\qquad [(Y-Y')^2]\le2lF+o(1).
```


## Amplifying the translation estimate

For $`|h|\ge l`$ split the shift into $`\lceil|h|/(2l)\rceil`$ equal pieces in the preceding range up to sign. For smaller shifts use the difference of two allowed shifts. By the triangle inequality for the square root of the integrated square and translation invariance,

```math
[Y(t)Y(t+h)]\ge l^2-M-lF(2+|h|/(2l))^2+o(1)
```

for every bounded shift at fixed $`l`$.

Average $`Y/l`$ with a nonnegative compactly supported probability density $`w`$ of finite squared norm, obtaining $`B`$. Average $`X/l`$ the same way to obtain $`A`$. If $`U,V`$ are independent with density $`w`$ then

```math
[B^2]\ge 1-M/l^2-(F/l)\mathbb E(2+|U-V|/(2l))^2+o(1).
```

On the other hand the pair formula gives the variance integral of $`A`$ about one on an interval of length $`N+o(N)`$ containing its support as $`\|w*1_{[0,l]}/l\|_2^2+o(1)\le\|w\|_2^2+o(1)`$. Such an interval exists by unit asymptotic density. Since $`A\ge B\ge0`$, $`(A-1)^2\ge B^2-2B`$ pointwise and $`[B]=M/l\le F`$.

Take $`R=9/10`$ and $`w(u)=3(1-u^2/R^2)_+/(4R)`$. Its squared norm is $`3/(5R)=2/3`$ and $`\mathbb E(U-V)^2=2R^2/5`$. Substitution, using $`\mathbb E|U-V|\le 2R`$, yields

```math
F_*(s)\ge\frac{1/3}{2+5/l+4R/l^2+R^2/(10l^3)}.
```

As $`s=3l`$ this proves the stated cubic constant. The argument uses no bound on triple correlations.

## Tail and subsequences

The limiting upper frequency of gaps in any fixed interval of positive lengths is at most its length by pair domination, including a one-sided interval at zero. This gives absolute continuity with density at most one for every weak subsequential law. To rule out escape of mean, repeat the sliding-count moment calculation at length $`T`$. Cauchy gives $`[1_{X>0}]\ge T/(1+T)+o(1)`$. The unoccupied length between the first and last points divided by $`N`$ is the average of $`(\mathrm{gap}-T)_+`$ up to endpoint conventions. Its limsup is thus at most $`1/(1+T)`$. This gives uniform integrability along the sequence and preserves mean one.

## Context and sources

The input is Theorem 1.1 of Kim, Marklof and Welsh for the fixed box. Altman and Chase study a different consequence of Poisson pair correlations concerning large gaps. My argument uses the translation cost of excess window counts to prevent a vanishing frequency of consecutive small gaps even when pair counts may concentrate.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11040) · [arXiv 2601.03209](https://arxiv.org/abs/2601.03209) · [arXiv 2210.17466](https://arxiv.org/abs/2210.17466)
