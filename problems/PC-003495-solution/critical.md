# The critical linear gain scale

This is a variational answer for the additive term at $`\beta=1`$, separate from the [leading-order solution](proof.md). It gives converging finite upper and lower bounds, without assuming a regular lattice of thresholds. I also give a characterization of the largest expected shared information at **additive** full-population optimality. All logarithms in this supplement are natural.

Scale the stimulus coordinate to $`x=NX`$, uniform on $`[0,N]`$, and put $`c=g_0>0`$. The slopes in this coordinate are at most $`c`$. Entropies of response variables and all mutual informations are unchanged. Use $`I`$ for full information, $`I_h=\mathbb E_S I(X;Y_S)`$ for half information with subset identities known, and set

```math
F_N(t)=\sup_{\rm feasible}\{(1-t)I+tI_h\}-\ln N,\qquad 0\le t\le1 .
```

The subset in this expression has exactly $`N/2`$ units, with $`N`$ even. The supremum includes the firing budget. The following limit exists and is finite for every $`t`$.

```math
F(t)=\lim_{N\to\infty}F_N(t).
```

In particular capacity is $`\ln N+F(0)+o(1)`$. Among sequences attaining capacity up to $`o(1)`$, the best expected shared information is

```math
\ln N+F(0)+2F'_+(0)+o(1). \tag{1}
```

Here “best” gives a limsup bound on the centered information for every such sequence and a matching sequence along all even $`N`$. The derivative is a one-sided variational characterization. No differentiability of a finite-population maximizer is needed.

## Computable bounds for $`F(t)`$

For integer $`n\ge2`$, $`cn\ge1`$, and $`m\ge0`$, put $`m`$ units at full slope $`c`$ in $`[0,n]`$. Let $`V_{n,m}(t)`$ maximize $`(1-t)I+tI_h`$ over their thresholds with a uniform stimulus on this interval. Only for this local problem, use **independent fair retention** in $`I_h`$ and no firing budget. Let

```math
A_n(t)=\sup\bigg\{\sum_m w_m V_{n,m}(t):
       \sum_m w_m=1,\quad w_m\ge0,\quad \sum_m mw_m\le n\bigg\}.
```

Define $`r=\lceil 2\log_2 n\rceil`$, $`b=n+r`$ and

```math
u=\frac{2}{2^r-1}+\frac{3r}{cb(1-e^{-cb})^2},\quad
 h(a)=(1+a)\ln(1+a)-a\ln a+\min(1,a)\ln2 .
```

Then

```math
\boxed{\frac{n}{b} A_n(t)-\ln b-h(u)
 \ \le\ F(t)\ \le\
 A_n(t)-\ln n+\frac{2(2+\ln(cn))}{c^2 n}.} \tag{2}
```

The width is $`O_c((\ln n)^2/n)`$ uniformly in $`t`$ because $`0\le V_{n,m}\le\ln(m+1)`$ by lifting with random thresholds as in [Section 5 of the split calculation](constants.md), so $`A_n\le\ln(n+1)`$.

Every $`A_n`$ is approximable to arbitrary accuracy by finite problems. Replacing masses above $`m=M`$ by mass at zero costs at most $`n\ln(M+1)/M`$ since $`\ln(m+1)/m`$ decreases. Below the cutoff the weight problem is a finite linear program. For fixed $`m`$ use a compact threshold grid and quadrature. For example a threshold perturbation by at most $`\epsilon`$ or a stimulus displacement by at most $`\epsilon`$ changes any bit's mean by at most $`c\epsilon/4`$. Coupling by common uniforms bounds either the marginal entropy change or the integrated conditional entropy change by $`m`$ times the binary entropy at $`c\epsilon/4`$ for sufficiently small $`\epsilon`$, by coding the bitwise differences. This gives an explicit grid and midpoint error rule. Cost may be high. These bounds do not require that the local optimum be unique.

## 1. Why the upper bound can use full gain

The independent logistic translation mixture in [the fixed-gain proof](constants.md) also applies to the firing probability itself by integration of the density. Every slope $`0<g<c`$ is thus a random threshold shift of slope $`c`$. Zero gain is a random constant. Lifting with these shifts, independent of the stimulus, upper bounds both full and average half information by the corresponding averages with shifted thresholds revealed. Constants may be replaced by extra full-gain units without decreasing information.

Clipping any exterior threshold to the interval increases or preserves each information objective. To see this, condition on any other observed responses. Write $`p`$ for the conditional firing probability given stimulus and $`\bar p`$ for its average over that posterior. For threshold $`\theta`$ the derivative of the conditional information of this unit is

```math
c\,\mathbb E[p(1-p)(\operatorname{logit}\bar p-\operatorname{logit}p)] .
```

When $`\theta\le0`$ we have $`p,\bar p\ge1/2`$. Then
$`p(1-p)(\operatorname{logit}p-\operatorname{logit}\bar p)\le p-\bar p`$
by integrating $`1/[v(1-v)]`$ between the two probabilities, separately in either order. Thus the derivative is nonnegative. The right endpoint follows by reflection. Neither operation needs to preserve the firing budget for the upper bound. Both coefficients in the objective are nonnegative.

## 2. Upper bound by cutting the stimulus interval

Fix $`n`$ and partition $`[0,N]`$ at a grid of spacing $`n`$ with offset chosen uniformly over one spacing. At most two cells are short. Give the decoder the cell label at a cost of at most $`\ln(N/n+2)`$. Inside the short cells all remaining information contributes $`o(1)`$ on average, by their probability at most $`2n/N`$ and the bound $`\ln(N+1)`$.

In a full cell use its own units first. Each exterior unit can add at most its conditional entropy given this cell. At distance $`s`$ of its threshold from the cell, the probability of a response opposite to the deterministic side, averaged over the cell, is at most $`e^{-cs}/(cn)`$. Its entropy is at most

```math
f(s)=\frac{e^{-cs}}{cn}(1+\ln(cn)+cs)
```

by the bound $`p\ln(e/p)`$ and monotonicity of that bound on $`[0,1]`$. For any one threshold, averaging over grid offsets bounds the sum of these costs over exterior full cells by $`(2/n)\int_0^\infty f(s)ds`$, since on either side their nearest edges have uniform grid offset. Multiply by $`N`$ units and cell mass $`n/N`$. The result is at most the last term on the right of (2), also when only a half population is observed.

For the local contributions, at fixed $`m`$ the joint retention law from a uniform equal split tends in total variation to the independent fair law, uniformly over which $`m`$ units occur. Thus the local score is bounded by $`V_{n,m}(t)+o(1)`$ for bounded $`m`$. Cells with more than $`M`$ units contribute at most $`n\ln(M+1)/M`$ in total by the same cutoff estimate, using that their weights are $`n/N`$ and counts sum to at most $`N`$. Put any unassigned mass at $`m=0`$. First let $`N\to\infty`$, then $`M\to\infty`$. The limsup is bounded by the right side of (2).

## 3. Lower bound by assembling blocks

Choose a finite mixture of local designs approaching $`A_n(t)`$. Place an even number $`K`$ of blocks of length $`b`$ consecutively in the center of $`[0,N]`$, losing less than $`2b`$ in total length. In the first half put each chosen design into the central $`n`$ units of length of its assigned block. Round each positive-count design frequency down and fill unused blocks by the empty design, keeping the average number of internal thresholds at most $`n`$. In the other half reflect the whole construction. Place $`r`$ identical full-slope units at each internal block boundary. At most $`K(n+r)\le N`$ units are used. Fill remaining places with zero-gain units. The complete design is symmetric and has exactly one-half average firing probability. The reflected designs have identical local scores.

Condition first on the stimulus lying in this central length $`Kb`$. By the chain rule the unconditional information is at least its conditional value times $`Kb/N`$, costing $`o(1)`$ since information is at most $`\ln(N+1)`$. The block index $`J=0,\ldots,K-1`$ is uniform. Within each block the chain rule, conditioning further on the central length $`n`$ and using the internal units, lower bounds conditional information by $`n/b`$ times the template value. For the observed half the finite list of templates again allows passage from sampling without replacement to fair independent retention. Let the approximation error of the finite mixture go to zero after $`N\to\infty`$.

To recover the block index, take $`\widehat J`$ to be the largest positive boundary index with at least one observed firing among its $`r`$ copies, or zero if none. Boundary $`j`$ starts block $`j`$. The following bounds apply both to a uniform equal split and to the full population. Conditional on block $`j`$ the distance $`s`$ from its start is uniform in $`[0,b]`$.

* Overestimation by a boundary $`l`$ cells ahead costs at most $`l`$ times the probability that some observed copy there fires. Summing over $`l\ge1`$ and averaging $`r e^{-c(lb-s)}`$ gives an upper bound $`r/[cb(1-e^{-cb})]`$ on the mean positive error.
* For underestimation by at least $`l\ge1`$, necessarily $`j\ge l`$ and none of the $`l`$ preceding boundaries ending at index $`j`$ has an observed positive copy. Consider only the farthest $`\lceil l/2\rceil`$ of them. The probability of observing no copy in this group is at most $`2^{-r\lceil l/2\rceil}`$, by the without-replacement bound, or zero for the full population. Otherwise some observed copy from the group has to err. Its union bound, averaged over $`s`$, is at most $`r e^{-cb\lfloor l/2\rfloor}/[cb(1-e^{-cb})]`$. Summing these bounds over $`l`$ gives at most $`2/(2^r-1)+2r/[cb(1-e^{-cb})^2]`$.

Thus $`\mathbb E|J-\widehat J|\le u`$ and conditional entropy of $`J`$ given observations and identities is at most $`h(u)`$ by coding the integer error. This adds at least $`\ln K-h(u)`$ to the lower bound. Since $`\ln K-\ln N\to-\ln b`$, this proves the liminf bound on the left of (2). Letting $`n`$ grow squeezes liminf and limsup together. The proof retains an exact equal split in the original problem.

## 4. Extracting the best simultaneous constant

$`F_N`$ is a supremum of affine functions with slopes $`I_h-I`$ uniformly bounded in $`[-C,0]`$ by the main proof. Its pointwise limit is convex with the same Lipschitz bound. For any sequence with $`I-\ln N\to F(0)`$, each fixed $`t>0`$ gives

```math
\limsup(I_h-I)\le\frac{F(t)-F(0)}{t}.
```

Let $`t\downarrow0`$. Conversely choose $`t_N\downarrow0`$ slowly so that $`F_N`$ approximates $`F`$ at $`0,t_N,2t_N`$ to $`o(t_N)`$. This is possible by a diagonal construction using a sequence of fixed positive $`t`$'s. A maximizing encoder for $`F_N(t_N)`$ exists by compactness. Its slope is between the left and right secants on these three points by the supporting-line property. Both secants converge to $`F'_+(0)`$. Bounded slopes then imply $`I-\ln N\to F(0)`$ as well. Finally $`\mathbb E_S I_S(A;B)=I+2(I_h-I)`$, proving (1). In particular the use of $`t\ge0`$ suffices. Applying the full-slope reduction directly to a negative coefficient of $`I`$ would require a different argument.

For a numerical check of the decoder in Section 3, [check.py](check.py) groups uniform equal splits by the number of retained copies at each boundary. It then sums over the boundary decisions using the independent failure probabilities at fixed stimulus and integrates within each block. The output includes both the small-instance means and the corresponding conservative bounds.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
