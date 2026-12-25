# How much timing information buys, and a one-pair counterexample

Here $`j`$ and $`v`$ are the long-time mean and variance per unit time. $`W`$ is the mean length of the record interval covering a stationary time. All variables are even in this supplement. The placement criterion of [Section 3](proof.md) cannot simply be dropped. There are bidirected, locally detailed-balanced networks with three connected milestone sets where even a **single pair** obeys

```math
\frac{2j^2}{v\sigma}>1.0296.
```

First, a stronger bound for arbitrary placements is available without measuring anything beyond the three record statistics already used in Section 2.

## 1. A family of stronger record bounds

For $`\delta>0`$ define the one-dimensional minimum

```math
m_\delta=\min_{0\le x<1}\left(1-\frac{x}{1+\delta}\right)
\frac{\operatorname{arctanh}\sqrt{x}}{\sqrt{x}},
```

where the last factor is one at zero. Under the assumptions of Section 2, for $`j\ne0`$,

```math
\boxed{\displaystyle \sigma\ge\sup_{\delta>0}
\frac{2j^2m_\delta}{v+\delta j^2 W}.} \tag{5}
```

For instance $`\delta=2`$ gives the simple bound $`2j^2/(v+2j^2W)`$. To see $`m_2=1`$, expand the last factor in powers of $`x`$. For $`k\ge1`$ the product coefficient is $`1/(2k+1)-1/[3(2k-1)]\ge0`$.

For the proof return to the marked excursions at fixed sampling mesh. Write $`a=a_0`$ and retain the symmetric measure $`\mu`$, corrected antisymmetric reward $`D_0`$ and duration $`\tau`$ of Section 2. Since the excursion intensity is $`(1+a)\mu`$ and $`\tau`$ is reversal-even, the variance has the exact form

```math
v=\int\left[(D_0-ja\tau)^2+j^2(1-a^2)\tau^2\right]d\mu .
```

This follows by expanding the square and canceling odd terms. The mean is

```math
j=\int a(D_0-ja\tau)\,d\mu+j\int a^2\tau\,d\mu .
```

Use Cauchy–Schwarz on the two summands, weighting the second component by $`1+\delta-a^2`$. Since $`\int\tau^2 d\mu\le W`$,

```math
\begin{aligned}
 j^2
 &\le (v+\delta j^2 W)\int
 \left(a^2+\frac{a^4}{1+\delta-a^2}\right)d\mu\\
 &=(v+\delta j^2 W)\int\frac{a^2}{1-a^2/(1+\delta)}\,d\mu\\
 &\le \frac{v+\delta j^2 W}{m_\delta}
 \int a\,\operatorname{arctanh}a\,d\mu
 \le \frac{\sigma(v+\delta j^2 W)}{2m_\delta}.
\end{aligned}
```

Take the mesh limit for each fixed $`\delta`$, just as in Section 2, then the supremum.

The minimum exists since its integrand diverges at one. It is strictly larger than $`\delta/(1+\delta)`$. For $`v,W>0`$ choose $`\delta=\sqrt{v}/(|j|\sqrt W)`$. Replacing $`m_\delta`$ by that strict lower bound gives precisely (2), so (5) is a strict improvement at every such point. It is positive using only a clock observable on the actual record, despite the lack of a commuting reversal.

For fixed $`j\ne0`$ and $`W>0`$, (5) even diverges as $`v\downarrow0`$. Indeed $`m_\delta/\delta\to\infty`$ as $`\delta\downarrow0`$. If a sequence of minimizers stays away from one this follows from the first factor, and if they approach one it follows from the last factor and $`1-x/(1+\delta)\ge\delta/(1+\delta)`$. First choose $`\delta`$ small, then $`v`$. I do not claim optimality of (5) among all possible clock bounds.

## 2. Explicit failure of the uncorrected bound

Consider the 39-site ring $`0,\ldots,38`$ with rates 7 clockwise (increasing index modulo 39) and 5 counterclockwise. Attach state 39 by a single undirected link to 12, rate 1 each way. The milestone assignment is

```math
\begin{aligned}
 A&=\{0,25,28,31,34,37\},\\
 B&=\{24,27,30,33,36\},\\
 C&=\{26,29,32,35,38,39\}.
\end{aligned}
```

Only sites 1 through 23 are hidden. To require **connected** milestone sets, link consecutive entries in each displayed list with rate $`10^{-5}`$ in both directions. We check the network both with and without these extra links. Count $`A\to B`$ with $`+1`$ and $`B\to A`$ with $`-1`$ and nothing else, using the last-visited label rule exactly.

The 40 microscopic states have uniform stationary law. Use equal state energies and an applied work in thermal units of $`\log(7/5)`$ per clockwise step, its negative for the reverse, and zero on all other edges. This gives local detailed balance. Only the ring bonds contribute to entropy production:

```math
\sigma=\frac{39}{40}(7-5)\log(7/5).
```

The hidden component touches all three sets. Traversing $`0\to24`$ along it without visiting 39 counts once. Inserting the backtrack $`12\to39\to12`$ changes this count to zero while changing no microscopic net edge current. This exposes why a microscopic current representation can fail.

### Independent formula for the mean

The five direct clockwise $`B\to A`$ bonds each contribute $`-2/40`$. In the other segment, let $`p_i`$ be the probability of reaching 24 before either 0 or 39 from $`1\le i\le23`$. With $`p_0=0,p_{24}=1`$ the increments obey

```math
7(p_{i+1}-p_i)=5(p_i-p_{i-1})+\mathbf 1_{\{i=12\}}p_{12}.
```

Thus $`p_{24}=p_1(S_{24}+S_{12}^2/7)`$ where $`S_k=\sum_{r=0}^{k-1}(5/7)^r`$. The forward successful rate is $`(7/40)p_1`$. Reversing such paths gives the backward rate by multiplying by $`(5/7)^{24}`$, since the displacement is exactly 24 and all interior holding factors cancel. The same argument works with the extra links, all of which are within observed sets. Hence

```math
j=\frac1{20}\left(\frac{S_{24}}{S_{24}+S_{12}^2/7}-5\right).
```


### Exact variance certificate

Use the augmented states $`i=(x,a)`$ where $`x`$ is the microscopic state, $`a`$ its last label. Every observed state has its own specified label and all three labels are possible on each hidden state. There are $`17+3\cdot23=86`$ states. On a microscopic jump to $`y`$ retain $`a`$ if $`y`$ is hidden and use the label of $`y`$ otherwise. Use the original rate and denote the pair reward by $`d_{ik}`$. This augmented chain is irreducible since every observed site can be reached and the connected hidden interval can be entered from any of the three sets.

Let $`G`$ be its row generator, $`r_i=\sum_{k\ne i}G_{ik}d_{ik}`$. Compute

```math
\pi G=0,\quad \pi\mathbf1=1,\qquad j=\pi r,\qquad
 Gh=j\mathbf1-r,\quad\pi h=0,\qquad
 v=\sum_i\pi_i\sum_{k\ne i}G_{ik}(d_{ik}+h_k-h_i)^2 .
```

The last equality follows from the predictable quadratic variation of the corrected reward martingale. The bounded endpoint correction does not affect $`v`$. No entropy is assigned to this augmented chain.

[check.py](check.py) performs both solves with rational arithmetic and verifies the independent formula for $`j`$. The following strict enclosures are certified in both variants:

```math
-0.21628<j<-0.21627,\qquad
0.13846<v<0.13848,\qquad
0.6755<2j^2/v<0.6757,\qquad
0.65612<\sigma<0.65613.
```

For the logarithm sum $`2\sum_{i=0}^{15} t^{2i+1}/(2i+1)`$ at $`t=1/6`$ and bound the remainder above by $`2t^{33}/[33(1-t^2)]`$. All comparisons are then rational, including the stronger ratio check at the start. Printed decimals are for convenience only. For the connected case the record clock $`W`$ is approximately $`5.40689`$, computed as twice the stationary expected residual time to the next change. The valid clock bounds remain below the microscopic entropy.

This example concerns a last-label current in an ordinary finite even-state jump system. No underdamped motion, mismatch between forward and reversed driving protocols, or non-stationary preparation is involved.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
