# A sharper probability by integrating out the first successful target

For the primary five-flavor model and the unrounded 2025 tolerance, I obtain

```math
\boxed{p=0.01063894,\qquad 0.0106369<p<0.0106410\quad\text{(95% simulation interval).}}
```

The probability is for **at least one** match. The expected count of qualifying largest-target trials in the noiseless null is 0.01070410. The count exceeds the probability even at this small tolerance. The distinction is larger at the 2026 tolerance. The computation uses the same [measurements, residual and finite family](proof.md) as the original direct scan.

## An exact union integral

Let $`n`$ be the number of labels, $`L`$ the log-mass span and $`d\in(0,1)`$ the tolerance. The true log masses are ordered independent uniforms, with joint density $`n!/L^n`$ on the simplex. Draw additive log errors $`\epsilon_1,\ldots,\epsilon_n`$ for the original labels as specified in the main analysis. Assign errors by true rank, even if measurements change order. By the largest-target argument in the main analysis, a hit exists if and only if some hit has its **measured** target at least as large as both its measured inputs.

Partition the union by the label of the *smallest measured mass that is the target of such a hit*. Ties have probability zero. If this label has true rank $`j`$, draw the other $`n-1`$ true log masses, sorted as $`x_1,\ldots,x_{n-1}`$, and put $`x_0=0,x_n=L`$. The missing true log mass belongs to $`[x_{j-1},x_j]`$. The others have measured log masses $`y`$, given by adding their respective errors with the $`j`$th error omitted. They can be sorted again for the following calculation.

For each ordered input pair $`a,b`$ from these other labels and each allowed $`r`$, set

```math
f=2\log[(r+1)e^{y_a/2}+(r-1)e^{y_b/2}].
```

The interval of successful measured log targets is

```math
I_{abr}=[\max(y_a,y_b,f-\log(1+d)),\ f-\log(1-d)].
```

An inverted interval is empty. Find the smallest measured log target $`m`$ of a qualifying hit **among the other labels alone**, or $`+\infty`$ if absent. The missing target wins exactly on the following set, up to ties,

```math
J_j=[x_{j-1}+\epsilon_j,x_j+\epsilon_j]\ \cap\
 (-\infty,m)\ \cap\ \bigcup_{a,b,r} I_{abr}.
```

Indeed an earlier measured target cannot use this larger missing value as input. This is why the upper limit $`m`$ can be found without knowing that value. Union length also counts multiple predictions of the same target just once.

Thus the random variable

```math
A=\frac nL\sum_{j=1}^n |J_j|
```

has expectation $`p`$. The $`n/L`$ is the ratio of the $`n`$-label simplex density to the $`(n-1)`$-label density. It is important to integrate the length rather than divide by the random neighbor spacing and average with the wrong law. Use the same $`n-1`$ draws and the same full set of errors for all $`j`$. The terms may be dependent, and linearity of expectation suffices. Independent repetitions are at the level of $`A`$.

For comparison, remove the $`m`$ cutoff and sum individual intersection lengths, including overlaps. This gives a variable whose expectation is the expected number of successful largest-target trials. Call its **zero-error** version $`K_0`$. With zero errors all insertion intervals just partition $`[0,L]`$ and the lists of predictions are identical across missing ranks. Hence $`K_0`$ needs only a single calculation. The same simplification applies to the noiseless union variable $`A_0`$.

## One-dimensional count integral and the small-tolerance limit

For the noiseless count, permutation invariance permits the use of unsorted independent uniform labels. For one trial order the two log inputs as $`y-g,y`$, and put the target at $`y+h`$ with $`h\ge0`$. For each of the two coefficient assignments $`(a,b)=(r+1,r-1),(r-1,r+1)`$, set

```math
F(g)=2\log(b+a e^{-g/2}),\qquad
 z(g)=L-g-F(g),\qquad
 u=\log(1+d),\quad v=\log(1-d).
```

All regimes evaluated here have $`F(L)>u`$, so the successful interval $`F(g)-u\le h\le F(g)-v`$ is already positive. Integrating over $`y`$ gives the weight $`(L-g-h)_+`$ and integrating over $`h`$ yields

```math
\mathbb E K_0=\frac{n(n-1)(n-2)}{2L^3}
 \sum_{r,(a,b)}\int_0^L
 \left[(z(g)+u)_+^2-(z(g)+v)_+^2\right]dg.
```

The prefactor counts ordered label triples. The two input-order regions are disjoint. Both orientations of the actual formula are already in the ordered trials. Numerical integration splits at the clipped roots $`2\log[(\exp((L+w)/2)-a)/b]`$ for $`w=u,v`$. The code compares orders 64 and 96 and independently checks a uniform composite midpoint rule with $`2^{19}`$ cells. For the latter, $`|z'|\le1`$ and $`|z''|\le1/4`$. The half-difference of squares has continuous derivative with Lipschitz constant at most $`1+(u-v)/4`$, by differentiating on each smooth piece. The resulting midpoint error bound is

```math
\frac{n(n-1)(n-2)\,2(r_{\max}-1)}{24(2^{19})^2}\left(1+\frac{u-v}{4}\right).
```

For the primary case this is below $`9.2\times10^{-11}`$. This bound is for truncation in exact arithmetic. The implementation evaluates both methods in binary64 and reports their agreement.

There is also a first-order expression for the **probability**, for a fixed finite search and noiseless log-uniform null,

```math
p_0(d)=\frac{2n(n-1)(n-2)}{L^3}\,d\!
 \sum_{r,(a,b)}\int_0^L z(g)_+\,dg+O(d^2).
```

First expand the count integral, using the Lipschitz derivative of the squared positive part. For the overlap correction, change to square roots of masses on their compact positive box. Each hit lies in a slab of thickness $`O(d)`$ around $`(r+1)t_A+(r-1)t_B-t_C=0`$. Two distinct trials have nonproportional normals. The unique negative component fixes the target and the proportionality, then the unequal inputs and $`r`$ are fixed. A negative proportionality would reverse the numbers of positive and negative components. Thus every pairwise intersection has probability $`O(d^2)`$ by a nonsingular two-coordinate change of variables and bounded density. Sum over the finite family. For the four-decade primary search this slope is **29.76389386**. Extrapolating a first-order approximation to a tolerance an order of magnitude larger loses accuracy.

## Precision and tests

Estimate $`p`$ by the mean of

```math
Y=A-K_0+\mathbb E K_0
```

using the same remaining log masses in both terms. The randomness of the number of available trials largely cancels. This coefficient of one is fixed, with no regression on the generated data. For an explicit finite-sample bound put

```math
H=\frac nL(n-1)(n-2)(r_{\max}-1)(u-v).
```

Since no trial interval exceeds $`u-v`$, $`0\le A\le nH`$ and $`0\le K_0\le H`$ by the noiseless partition. Hence $`Y`$ lies in an interval of length $`(n+1)H`$. For $`N`$ independent draws let $`s^2`$ be their sample variance with denominator $`N-1`$. I use [Maurer and Pontil, Theorem 4](https://arxiv.org/abs/0907.3740) after rescaling, in both directions, with $`t=\log(4/.05)`$, giving the marginal 95% radius

```math
\sqrt{2s^2t/N}+\frac{7(n+1)Ht}{3(N-1)} .
```

This is a bound under ideal independent draws and exact evaluation. The numerical count integral is checked separately. Reported limits below are rounded outwards. Intervals describe numerical sampling at a fixed prior and threshold. They are marginal across rows and exclude physical input and model uncertainty.

## Results

All probabilities and interval limits in this table are **percent**. All four cases have five flavors, including the six-decade prior. The last row uses the observed minimum of the longer scan, $`(u,d,c,10)`$, in its own reference edition.

| Mass inputs | Decades | Maximum r | Draws | Noiseless expected count ×100 | Controlled probability | 95% interval |
|---|---:|---:|---:|---:|---:|---:|
| 2025 | 4 | 6 | 2,000,000 | 1.070410 | 1.063894 | 1.06369–1.06410 |
| 2026 | 4 | 6 | 2,000,000 | 9.761886 | 9.239345 | 9.23522–9.24347 |
| 2025 | 6 | 6 | 500,000 | 0.992254 | 0.986026 | 0.98560–0.98645 |
| 2025 | 4 | 10 | 500,000 | 0.221755 | 0.221462 | 0.22135–0.22157 |

Three checks help interpret the differences.

* In the first row the uncontrolled union integral gives 1.06294% with standard error 0.00045 percentage points. Controlling for the count reduces that standard error to 0.000044 percentage points. Compared to using one Bernoulli scan per draw, the estimated variance per draw drops by a factor of about 27,300. A conditional draw costs more than a direct draw.
* The estimated effect of adding observational errors to the **null draws**, holding the 2025 threshold fixed, is $`-0.000021`$ percentage points with a marginal interval $`[-0.000272,0.000231]`$ percentage points from $`A-A_0`$. This is distinct from changing the **observed** tolerance. The latter can move the probability by many percentage points.
* On the noisy primary null, the expected excess of the count above the indicator of at least one hit is $`0.00006512`$ in probability units. At the updated tolerance it is $`0.005225`$. The counting correction in this comparison uses noisy counts and the noisy union on identical draws. A count is not itself a look-elsewhere probability.

[blocks.csv](blocks.csv) gives the sums and sums of squares of each variable over independent batches of 10,000 draws. `conditional` is $`A`$, `controlled` is $`Y`$, `noiseless` is $`A_0-K_0+\mathbb E K_0`$, `noise_delta` is $`A-A_0`$, `excess_hits` is the noisy count minus $`A`$, and `raw_count` is $`K_0`$. The variance uses the individual sums of squares and includes dependence among contributions for different missing targets in the same draw.

Running `python3 -IB check.py` recalculates the original direct scan, the analytic controls and the table. It tests the integration routine against 128 independent breakpoint calculations including broad windows and closely spaced inputs, then regenerates the first and last batch of each row. To regenerate all five million integration draws run `python3 -IB conditional.py --generate` in a copy, then run the checks again. The two simulation methods use different seeds. The improved estimates here refine the direct frequencies without changing the model choices.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
