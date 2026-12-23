# Distance bounds at regular class S cusps with a twist-density threshold on the sphere

## Revised result

The corrected bulk anomalies give a deficit at most of order inverse rank squared for the families specified below. For twisted D spheres with t > (8n+4)/3 we also obtain a uniform inverse-rank bound, sharp in order for these two anomaly estimates alone. No estimate is claimed from them in the intervening cancellation strip 2(n+1) < t ≤ (8n+4)/3.

### Sphere estimates and a second rate

Here $B$ is the single-defect normalization, half the coefficient of $g-1$ in the bulk hypermultiplet count. Use (1) and (2) below. When $ts\le2r$ take $\epsilon=0$. Otherwise the order-two monodromies multiply to the identity, so $t$ is even.

* For $`A_{2n-1}`$, $`t(n-1)>4n-2`$ forces $t\ge6$. At $n\ge4$, $`T/B=(n-1)(4n+1)/(2(4n^2-1))\ge17/42`$ by cross multiplication. Hence $`h\ge tT-2B\ge(3/17)tT`$ and one can take $`\epsilon=17/[4n(4n+1)]`$.
* For $`D_{n+1}`$ the inverse-square theorem below is restricted on a sphere to $`t\le 2(n+1)`$ or $`t\ge4(n+1)`$. In the latter case $`2B/(tT)\le(2n+1)/(3(n+1))<2/3`$, giving $h\ge tT/3$ and $`\epsilon=3/(2T)`$.

There is a further conclusion outside the inverse-square theorem. Write $`t=(8n+4)/3+\delta`$ in type D. Whenever $`\delta>0`$, evenness implies $\delta\ge2/3$. Consequently

$$
\frac{v-h}{h}\le\frac{(n-1)/3+\delta/2}{2n(n+1)\delta}\le\frac1{4(n+1)}.
$$

For $\delta\ge cn$ with any fixed $`c>0`$ this also recovers the inverse-square rate. At $n=3k,t=8k+2$ the ratio of the two estimates attains the last bound, without implying physical saturation. At $t=2n+4$ the lower estimate for $h$ is instead $`4n(n+1)(4-n)/3`$, nonpositive for $n\ge4$. The proof cannot divide by that estimate. In the unpunctured check below the numerator $2v+h$ is $`(g-1)(6B+2r)`$, consistent with the doubled bulk coefficient.

**Theorem.** Consider unitary four-dimensional $\mathcal N=2$ class S theories with parent $J$ of rank $r\to\infty$, ordinary regular defects, and the anomaly formulas specified below. Allow arbitrary untwisted defects for both classical simply-laced series and also the order-two twisted defects of $`A_{2n-1}`$ and $`D_{n+1}`$ subject to the sphere restriction above. Take any conformal weak gauging cusp preserving $\mathcal N=2$, including partial degeneration. Write $`D=\dim G_{\rm free}>0`$. Then

$$
 \alpha^2=\frac{2c}{D}\ \ge\ \frac12-O(r^{-2}) .
$$

The estimate is uniform within those restrictions in genus, number and labels of punctures, and choice of weak gauge subgroup. In particular it needs no assumption that $D$ is comparable to the parent dimension. It applies to the fixed-number large-rank cusps in the question within these families. We assume the anomaly counts describe the actual SCFT, including decoupled sectors counted in $c$. We exclude bad fixtures to which naive anomaly addition does not apply.

[Stress-Testing Swampland Bounds with Class S Theories, §3](https://arxiv.org/abs/2608.28333) analyzes, in particular, the closed $`T_N`$ gluing family and limits at fixed rank. Our argument bypasses the counting of tubes and controls the potentially negative local anomaly differences of twisted punctures, even on a sphere.

## A cusp inequality

Set $`v=4(2a-c)`$ and $`h=4(5c-4a)`$, so $12c=2v+h$. The conformal anomalies are constant along the conformal gauging. At zero coupling the $D$ free vector multiplets contribute $D$ to $v$, and each unitary matter sector contributes a nonnegative number by $a/c\ge1/2$ for a supersymmetric sector (see [the conformal collider bounds](https://arxiv.org/abs/1603.03771)). Apply the bound to each irreducible sector, counting free fields directly. Hence $v\ge D$. If $v-h\le\epsilon h$ with $h\ge0$, this gives

$$
 \alpha^2=\frac{2v+h}{6D}\ \ge\
 \frac13+\frac1{6(1+\epsilon)}
 =\frac12-\frac{\epsilon}{6(1+\epsilon)}.                         \tag{1}
$$

In particular $h\ge v$ suffices at any rank. Merely knowing $a-c$ is small compared to a **parent** anomaly would not suffice if large bulk and puncture terms cancel. We compare to the actual $h$ instead.

## Local bounds

Use the notation of [Chacaltana, Distler and Tachikawa, table 1 and (3.16), (3.19)](https://arxiv.org/pdf/1203.2930). Let $`B=8|\rho_J|^2=\frac23 h_J^\vee\dim J`$, with $\rho$ a Weyl vector and long roots normalized to squared length two. For genus $g$ the bulk contributions to $`(h,v)`$ are $`(g-1)(2B,2B+r)`$. At puncture $i$ let $\mathfrak k$ be its Nahm algebra, $x$ the dominant half of the Dynkin element and $`\mathfrak k_j`$ the grade-$`j`$ piece under $x$. The two useful local formulas are

$$
 h_i=B-8\rho_{\mathfrak k}\cdot x+\tfrac12\dim\mathfrak k_{1/2},
 \qquad
 v_i-h_i=\tfrac12(r-\dim\mathfrak k_0-\dim\mathfrak k_{1/2}).
$$

Thus $`v_i-h_i\le (r-\operatorname{rk}\mathfrak k)/2`$ since grade zero contains the Cartan. Also $`\alpha_j(x)\le1`$ on every simple root by the $0,1,2$ weighted Dynkin labels. Summing the resulting inequality over positive roots yields
$`\rho_{\mathfrak k}\cdot x\le\rho_{\mathfrak k}\cdot\rho_{\mathfrak k}^\vee`$, where the coweight on the right pairs to one with every simple root.

Untwisted punctures therefore satisfy $`h_i\ge0`$ and $`v_i-h_i\le0`$. For a twist write $s=r-n$ for the rank loss and $`T=B-8\rho_{\mathfrak k}\cdot\rho_{\mathfrak k}^\vee`$. Both $`B_n`$ and $`C_n`$ give $`\sum_{j=1}^n j(j-\frac12)=n(n+1)(4n-1)/12`$ for this pairing. In $`B_n`$ use orthonormal coordinates with the two vectors having reversed components $j-\frac12$ and $j$. In $`C_n`$ use squared coordinate length $1/2$ with components $j$ and $2j-1$. Substitution gives

| Parent | Nahm algebra for twist | $s$ | $B$ | $T$ |
|---|---|---|---|---|
| $`A_{2n-1}`$ | $`B_n`$ | $n-1$ | $`\frac43 n(4n^2-1)`$ | $`\frac23 n(4n^2-3n-1)`$ |
| $`D_{n+1}`$ | $`C_n`$ | $1$ | $`\frac43 n(n+1)(2n+1)`$ | $`2n(n+1)`$ |

For $t$ twisted punctures this proves two simultaneous estimates

$$
 h\ge2(g-1)B+tT,\qquad v-h\le(g-1)r+ts/2.                          \tag{2}
$$

For a purely untwisted surface set the twist terms to zero.

## Uniformity, especially genus zero

* For $g\ge1$ take $`\epsilon=\max(r/(2B),s/(2T))`$ omitting the second ratio without twists. Multiply the first inequality in (2) by $\epsilon$ to dominate the second. If both positive terms are absent, $v-h\le0$ already.
* On the sphere, $ts\le2r$ immediately gives $v\le h$. This includes all untwisted spheres. In both this case and the preceding zero-deficit case, $`h\ge v\ge D>0`$.
Every displayed choice of $\epsilon$ is $`O(r^{-2})`$. Equation (1) proves the claim, including sequences in which the number of twisted punctures changes with rank. As checks, for a genus-one untwisted family the bound is exact as an inequality at finite rank. For an unpunctured $`A_{N-1}`$ surface with $`g>1`$ and all $`3(g-1)`$ tubes gauged weakly, direct substitution of $`D=3(g-1)(N^2-1)`$ gives $`\alpha^2=(2N^3-N-1)/(9(N^2-1))`$, the known example. The uniform estimate makes no prediction of saturation there.

## Scope of the remaining question

In any $\mathcal N=2$ weak gauging, a deficit $\alpha^2\le1/2-\delta$ would require $`v-h\ge3(v-D)+6\delta D`$. Thus anomaly deficits large on the **actual** gauged scale, after paying for interacting-sector vectors, would be necessary. The proof rules this out in the stated large-parent-rank families. It does not constrain all irregular constructions, twisted $`A_{2n}`$, fixed parent rank with growing topology, general non-class-S matter or theories with only $\mathcal N=1$. The unrestricted conjecture remains open.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
