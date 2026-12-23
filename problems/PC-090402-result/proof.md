# An all-adjacent-pairs rainflow bound K < 11.34 using amplitude thresholds

Constructive upper side of the requested enclosure. The lower side and the factor 1.10 target remain open.

The comb of radix 900 gives $`K<11.34`$, improving $`11.4062`$. A different neighboring pair is clipped at each variation threshold. This allows every adjacent interaction to contribute without double counting and needs no interval quadrature.

## Two tones

Write $`V_c`$ for cyclic truncated variation and $`P_s=V_{2s}/4`$. A sinusoid of amplitude $`A`$ and frequency $`k`$ gives $`P_s=k(A-s)_+`$. We use the problem identity for variation, hence

```math
\sum r_i^4=192\int_0^\infty s^2 P_s\,ds.
```

For a pair of frequencies $`1,b`$ with even $`b=900`$ and amplitudes $`B,A`$, respectively, set $`f(x)=\int_0^\pi(\sin u-x)_+du/2`$. For $`0\le s\le A`$,

```math
P_s\le B+(A-s)+\sum_{i=1}^{b-1}(Af(Bm_i/(bA))-s)_+,\qquad
0\le m_i\le1,\quad\sum m_i\ge 2b/\pi-9.\tag{1}
```

Here the $`m_i`$ depend only on phases. Zero amplitudes follow by limits.

For details, place the slow maximum at zero and let $`w`$ be the sum. Track it in a tube of radius $`s`$ by starting at $`\min(w(0)+s,B+A-s)`$ and projecting the previous value onto $`[w(t)-s,w(t)+s]`$ along each monotone piece. This gives a path $`y`$ in the tube with $`|y|\le B+A-s`$. Start afresh at the slow minimum with the lower initialization specified below. Its variation bounds $`V_{2s}`$. We must account for the joins as well as the two half-periods.

On the first half every upward run of the tracker starts after a decrease at the upper tube wall, or from the initial upper wall (starting at the cap precludes a rise until a decrease occurs). Thus total rise is bounded by a sum of $`(w(v)-w(u)-2s)_+`$ on disjoint ordered intervals. Indeed take from the last fall to the last rise in each consecutive string of rises separated only by flats. The reversed assertion holds for downward runs on the other half. For the first downward run starting at $`\pi`$ one must account for a possible initial position above the lower wall. To avoid that issue use the following version: **track independently on the second half**, starting at $`\max(w(\pi)-s,-B-A+s)`$, and join at $`\pi`$ by a downward jump. The closing jump is still upward. In the preceding net-change estimate the two jumps are in the favorable directions: the variation is twice the first starting value minus twice the second starting value plus twice the two opposing variations. Both jumps stay inside their tubes.

Every positive gain on the first half can be shortened to an interval on one rising arc of the fast tone. Shift its left endpoint forward by whole fast periods until the length is at most one period, which only improves the gain. Trim decreasing ends. If the gain traverses a fast maximum before ending on another rising arc, cut it at the first such maximum since the slow part decreases. Disjointness is preserved. On one rising arc the total of the retained excesses is at most its positive variation less $`2s`$, clipped at zero. Writing $`m`$ for the minimum absolute slow sine there, integration of the positive derivative bounds this variation by $`2Af(Bm/(bA))`$. Negate on the other half. There are at most $`b+1`$ opposing arcs in total: after folding the second half back by $`\pi`$ they partition $`[0,\pi]`$ into intervals of length at most $`\pi/b`$, because $`b`$ is even. Their minima sum to at least $`2b/\pi-\pi`$ by integrating the 1-Lipschitz sine.

This gives the variation bound with all the opposing terms. It holds also above $`A`$ with first term $`(B+A-s)_+`$ and zero opposing terms. Retain only the largest $`b-1`$ opposing amplitudes, padding if needed. Indeed the pair has at most $`b`$ full ranges by the derivative degree. A bound on sums of positive parts at every threshold implies a bound on the sum of the largest $`j`$ half-ranges by taking the infimum after adding $`js`$. Thus only the largest $`b`$ bounding entries are needed, and taking the maximum over $`j`$ recovers the positive-part bound. Discarding at most two minima proves (1).

## Integrating disjoint threshold intervals

Use $`M`$ tones of frequencies $`b^j`$, amplitudes $`A_j=a^jR_j`$, $`a=b^{-1/4}`$, $`0\le j<M`$, with independent standard Rayleigh radii and independent uniform phases. Write $`T_j=\sum_{i>j} A_i`$. On $`s=T_j+u`$, $`0\le u\le A_j`$, the usual comb bound is

```math
P_s\le\sum_{i<j} b^i A_i+b^j(A_j-u).
```

Indeed higher frequencies cost only the threshold $`T_j`$ by their sup norms, and the lower ones cost their ordinary variation. The same triangle inequality lets us apply (1) to frequencies $`j-1,j`$ together, with threshold $`u`$, multiplying by $`b^{j-1}`$ for repetition. Thus for every $`j\ge1`$ subtract from this bound

```math
b^{j-1}\sum_i [(A_j-u)-(A_j f_i-u)_+],\qquad f_i=f(A_{j-1}m_i/(b A_j)).
```

The intervals do not overlap except at endpoints, and above the largest threshold the variation vanishes.

The uncorrected piecewise linear bound equals $`\sum_{j=0}^{M-1}(b^j-b^{j-1})(T_j+A_j-s)_+`$ with the initial coefficient taken as one. Its integrated cost divided by $`16M`$ tends in expectation to $`(1-1/b)\mathbb E Y^4`$, where $`Y=\sum_{i\ge0}a^iR_i`$. First consider the auxiliary quantity

```math
G=\frac1b\sum_i \mathbb E[(R+aY)^4-(Rf(R' m_i/(ba))+aY)^4],
```

with independent $`R,R',Y`$ and fresh uniform phases. The lower integration endpoint for each hinge difference is $`T_j`$. More precisely, for $`C\ge0`$,

```math
12\int_0^C(T+u)^2(C-u)\,du=(T+C)^4-T^4-4T^3C.
```

Consequently the actual improvement uses the displayed $`G`$ **minus** the terms $`4(aY)^3R(1-f)`$ averaged over $`i`$. Equivalently keep just powers $`p=2,3,4`$ of $`R`$ in $`G`$. All limits follow by fourth-mean convergence of the geometric tails and Cesàro averaging. Since $`S=M`$ this gives

```math
K\le\frac{\log b}{8}[(1-1/b)\mathbb E Y^4-G_{\ge2}].
```


## Rational certificate

Write $`r_p=\mathbb E R^p`$, $`y_p=\mathbb E Y^p`$. For $`x\ge0`$,

```math
1-f(x)^p\ge p\pi x/2-(p+\tbinom p2\pi^2/4)x^2.
```

Indeed $`1-f`$ is the integral of $`\min(\sin u,x)/2`$, at most $`\pi x/2`$ and at least $`\pi x/2-x^2`$ by the chord lower bounds on the two half-sines. Apply the quadratic Bonferroni bound. Using (1) and $`m_i^2\le1`$ yields

```math
G_{\ge2}\ge\sum_{p=2}^4\binom4p a^{4-p}y_{4-p}\left[\frac{p\pi r_{p-1}r_1}{2ba}(2/\pi-9/b)-\frac{2(p+\binom p2\pi^2/4)r_{p-2}}{(ba)^2}\right].
```

The test uses $`Y\stackrel d=R+aY'`$ with independent right-hand variables, Machin's identity with alternating series, and a lower Taylor bound for the exponential.

## Context and sources

I use Zhang and Cui's [proposal proof, sections 3–8](https://github.com/DelicateNorman/spectral-rainflow-limit/blob/02fd503ea3ad30927f8e6c59cf0bcec63823855f/proof.md) for the cyclic identities and geometric comb. [#3672](https://github.com/OpenRSI-Foundation/physics-commons/issues/3672) gave the stronger lower bound and an upper bound of 11.467294. [#3760](https://github.com/OpenRSI-Foundation/physics-commons/issues/3760) introduced [slope clipping on disjoint pairs](https://github.com/H-Freax/physics-commons-submissions/blob/8df044228707aaf8dcb7902b6feae2f7f236f4d5/PC-90402/submission/solution.md). My increment is to pair in threshold space, with a short variation argument and an elementary moment certificate.

[Proposal #3441](https://github.com/OpenRSI-Foundation/physics-commons/issues/3441) · [Source 1](https://github.com/DelicateNorman/spectral-rainflow-limit/blob/02fd503ea3ad30927f8e6c59cf0bcec63823855f/proof.md)
