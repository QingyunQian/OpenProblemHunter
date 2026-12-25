# How many bits does a random split actually cost?

The [main proof](proof.md) gives the requested leading behavior, including at the linear gain scale. Here I compute the loss more precisely. In this supplement all logarithms and all information quantities are **in nats** unless marked otherwise. Divide by $`\ln 2`$ to get bits. Use

```math
G=g_0N^\beta,\quad I=I(X;Y),\quad
 C_N=\sup I,\quad L_S=I-I(X;Y_S).
```

Information for a subset is evaluated with its identities known. Shared information for the split is $`I-L_S-L_{S^c}`$. An encoder optimal to leading order has $`I/\ln N\to\gamma=\min((1+\beta)/2,1)`$. Optimal to additive accuracy means $`C_N-I=o(1)`$, a stronger condition.

## Results

1. For every $`\beta`$ and every leading optimizer, the realized posterior width has exponent $`-\gamma`$ in probability, with the log exponent also converging in mean absolute deviation. This applies to the full and either randomly chosen half experiment.
2. If $`0\le\beta<1`$, then **every leading optimizer** satisfies $`L_S\to(\ln 2)/2`$ in mean absolute deviation over splits. Thus the cost in shared information tends to exactly **one bit**. In particular the maximal expected shared information is $`C_N-\ln 2+o(1)`$. For $`0<\beta<1`$,

```math
C_N=\tfrac12\ln\frac{NG}{2\pi e}+o(1).
```

For $`\beta=0`$ replace $`G`$ in the last formula by the optimal geometric mean Fisher information of a single unit. Section 4 characterizes that design, including the exact gain at which one central threshold ceases to be optimal.
3. If $`\beta>1`$, then $`C_N=\ln(N+1)+o(1)`$. For every **additive** optimizer,

```math
L_S\longrightarrow c_*=\sum_{j=1}^\infty \frac{j\ln j}{2^{j+1}}
```

in mean absolute deviation. The cost in shared information is $`2c_*/\ln 2`$ bits in the limit.
4. At $`\beta=1`$ a separate [finite-block theorem](critical.md) gives the additive capacity constant with explicit upper and lower errors. It also characterizes the best expected shared constant among additive optimizers. The leading law needs no constant-level optimization.

## 1. Arbitrary priors and the random posterior width

We need one fact from the main proof in slightly more general form. Uniformly over the stimulus prior on $`[0,1]`$,

```math
0\le \mathbb E_S L_S\le C .
```

Indeed the within-cell KL argument and the uniform conditional tail for the cell decoder both hold without a prior assumption. If the prior has atoms assign endpoints to either adjoining cell.

Return to the uniform prior. For a response vector $`y`$ of any fixed subset let $`p_y(x)`$ be its likelihood. If $`M_Y`$ is the maximum posterior density, then

```math
\mathbb E M_Y=\sum_y\max_x p_y(x)
 \le1+\tfrac12\int_0^1\sum_y|p_y'(x)|dx
 \le1+\min\{N,\tfrac12\sqrt{NG}\}.
```

The first bound adds positive variation to the left endpoint values, using $`\sum p_y'=0`$. For the last use either the sum of the individual Bernoulli absolute score expectations $`2g_i p_i(1-p_i)`$ or Cauchy–Schwarz on the joint score and then in $`x`$, with $`\int J\le NG`$ for the Fisher information $`J`$ of the subset.

The realized posterior entropy $`h_Y`$ satisfies $`-h_Y\le\ln M_Y`$. Hence the expectation of $`(-h_Y-\gamma\ln N)_+`$ is bounded by integrating an exponential Markov tail. For the full or a random half of a leading optimizer $`\mathbb E[-h_Y]=\gamma\ln N+o(\ln N)`$, so the negative deviation is $`o(\ln N)`$ as well. Thus $`h_Y/\ln N\to-\gamma`$ in $`L^1`$. The log-concavity estimate in the main proof gives the same conclusion for $`\ln\operatorname{sd}(X\mid Y)/\ln N`$. This concerns typical posterior widths in fixed stimulus units and allows exceptional stimuli to affect the arithmetic mean square error.

## 2. Uniform local information below linear gain

For a deterministic population or subpopulation of at most $`2N`$ units define

```math
J(x)=\sum_i g_i^2 p_i(x)(1-p_i(x)),\qquad
 i(x)=D_{\rm KL}(\mathcal L(Y\mid x)\Vert\mathcal L(Y)).
```

Use the uniform prior. In particular $`I=\int i(x)\,dx`$. The logarithmic likelihood $`\ell_y(x)`$ has deterministic second derivative $`-J(x)`$ and $`|\ell_y'|\le2NG`$. Integrating over an interval of length $`1/(1+2NG)`$ containing $`x`$ gives $`0\le i(x)\le1+\ln(1+2NG)`$. This bounds the positive part of the log likelihood-to-marginal ratio even before taking expectation.

Fix $`0<\delta<1-\beta`$, let $`B=NGN^{-\delta}`$, and use $`R=(\ln N)^2`$. At all $`x`$ with $`J(x)\ge B/4`$ and distance at least $`3R/\sqrt B`$ from the endpoints,

```math
i(x)=\tfrac12\ln\frac{J(x)}{2\pi e}+o(1), \tag{1}
```

uniformly over populations. Here are details to handle triangular arrays, small regions of bad design and the hard prior endpoints.

Write $`Z=\ell_Y'(x)/\sqrt{J(x)}`$. At fixed $`x`$ it is centered, of variance one, a sum of independent terms bounded by $`G/\sqrt{J(x)}=O(N^{-(1-\beta-\delta)/2})`$. Bernstein's inequality gives $`\Pr(|Z|>\ln N)\le2e^{-c\ln^2 N}`$. Also $`|J'|\le GJ`$, so for $`|t|\le R`$,

```math
\ell_Y(x+t/\sqrt J)-\ell_Y(x)
 =Zt-t^2/2+O(G R^3/\sqrt J)=Zt-t^2/2+o(1).
```

Here $`J=J(x)`$. For $`|Z|\le\ln N`$, at $`\pm R`$ this log ratio is below $`-R^2/4`$ and its outward derivatives in $`t`$ are at most $`-R/2`$, by integrating the curvature. Concavity bounds both remaining tails by exponentials. Integrating the likelihood ratio over the prior interval therefore gives $`\sqrt{2\pi/J}\exp(Z^2/2)(1+o(1))`$. Taking minus its logarithm and expectation proves (1). On the exceptional score event the absolute log ratio after integration is bounded by $`2NG`$ using the derivative bound, and $`Z^2`$ is polynomially bounded. Thus both tail errors vanish. This direct proof does not require an asymptotic normality hypothesis for the score. It also gives posterior normal shape in the $`t`$ coordinate, centered at $`Z`$, on the same high-probability event.

For context, links between Fisher and mutual information in sensory populations are developed by [Brunel and Nadal](https://pubmed.ncbi.nlm.nih.gov/9744895/) and in [Huang and Zhang](https://arxiv.org/abs/1611.01414). The uniformity in the gain cap and designs is important here.

## 3. The one-bit law and the capacity calculation

Append $`m=\lceil N^{1-\delta/2}\rceil`$ independent units at gain $`G`$ with uniformly spaced midpoint thresholds. Write $`J_+`$ for the enlarged information. The additional curvature is between $`c(g_0)mG`$ and $`C(g_0)mG`$ uniformly. Indeed the midpoint sum of the logistic density $`G p(1-p)`$ as a function of threshold, divided by $`m`$, differs from its integral by at most its total variation divided by $`m`$, of order $`G/m=o(1)`$. Its integral is bounded below by a positive constant and above by one. Thus (1) applies to the enlarged population except on endpoint intervals of total length $`O(R/\sqrt B)`$, whose contribution even after multiplication by $`\ln N`$ vanishes. We have, uniformly,

```math
I\le I_+=\tfrac12\int_0^1\ln\frac{J_+(x)}{2\pi e}\,dx+o(1)
 \le\tfrac12\ln\frac{(N+m)G}{2\pi e}+o(1). \tag{2}
```

Appending units here is solely a device for an upper bound. Jensen and $`\int J_+\le(N+m)G`$ give the last inequality.

For $`0<\beta<1`$ use $`N`$ midpoint thresholds at the full gain. They meet the budget by reflection and $`J/(NG)`$ is bounded above and below by positive constants and tends to one at every interior $`x`$, by the same integral argument. Thus (1) and bounded convergence attain the last bound to $`o(1)`$.

Now let the original population be any leading optimizer and allow also $`\beta=0`$. The set $`E`$ of points with $`J<B`$ has measure $`o(1)`$. Indeed $`\int\ln(J_+/(NG))\ge-o(\ln N)`$ by the leading coefficient and (2). The positive part integrates to at most $`1+m/N`$ by $`\ln^+ u\le u`$, whereas on $`E`$ the integrand is at most $`-(\delta/2)\ln N+O(1)`$. Include in $`E`$ the endpoint intervals above.

At $`x\notin E`$, the half Fisher information $`J_S`$ has mean $`J/2`$ and variance at most $`G^2 J`$, by sampling nonnegative terms without replacement with each at most $`G^2/4`$. With probability $`1-O((G^2/B)^{1/2})`$, $`|J_S/J-1/2|\le(G^2/B)^{1/4}`$. Apply (1) to both populations, and the logarithmic pointwise bound on the exceptional splits. Since $`G^2/B`$ decays polynomially, the pointwise difference $`i(x)-i_S(x)`$ converges in $`L^1(S)`$ uniformly here to $`(\ln 2)/2`$.

To control the discarded stimuli one cannot simply multiply $`o(1)`$ by a logarithmic upper bound. For any measurable $`E`$ of mass $`a>0`$ there is the exact identity

```math
\int_E(i-i_S)\,dx
 =aL_S(X\mid X\in E)
 +a\left[D_{\rm KL}(P_{Y|E}\Vert P_Y)-D_{\rm KL}(P_{Y_S|E}\Vert P_{Y_S})\right].
```

Here the first term uses the population information loss with the *prior* conditioned on $`E`$. This is the KL chain rule obtained by inserting the two conditional marginals. Both terms are nonnegative by data processing, and the bracket is at most $`\ln(1/a)`$ by mixture domination. Section 1 gives the average bound $`a(C+\ln(1/a))`$. Consequently $`L_S\to(\ln 2)/2`$ in $`L^1(S)`$. Apply this to both halves. To maximize expected shared information, any near-maximizer is leading optimal by the main proof, so the same one-bit loss applies. Conversely a capacity optimizer attains it.

## 4. Fixed gain cap and the first change in the optimal design

Here $`\beta=0`$ and $`G=g_0`$ is fixed. Let $`l(t)=1/(4\cosh^2(t/2))`$. For a probability measure $`\pi`$ on thresholds define

```math
F_\pi(x)=\int_0^1 G^2 l(G(x-\theta))\,d\pi(\theta),\qquad
 V_G=\max_\pi\int_0^1\ln F_\pi(x)\,dx .
```

Then

```math
C_N=\tfrac12\{\ln(N/(2\pi e))+V_G\}+o(1).
```


To justify the use of full gain, for $`0<g<G`$ the logistic density $`g l(gt)`$ is a mixture of translates of $`G l(Gt)`$. For a short proof its characteristic function at $`u`$ is $`(\pi u/g)/\sinh(\pi u/g)`$ by the beta integral, using $`p=(1+e^{-gt})^{-1}`$ as variable. Here $`\pi`$ in the transform is the number pi. Euler's product for $`\sinh`$ gives the characteristic function ratio as the product over $`j\ge1`$ of

```math
\frac{1+u^2/(jG)^2}{1+u^2/(jg)^2}
 =\frac{g^2}{G^2}+\frac{1-g^2/G^2}{1+u^2/(jg)^2}.
```

Each factor is a mixture of a point mass at zero and a centered Laplace law. Independent summands converge in mean square because their variances are summable. This proves the mixture claim. Multiplying by $`g`$, each unit's Fisher contribution is $`g/G`$ times the corresponding mixture at gain $`G`$. Clipping translated thresholds to $`[0,1]`$ only increases this contribution on the stimulus interval. Gain zero contributes nothing. Thus (2) before Jensen is bounded by the asserted formula up to $`o(1)`$.

The maximum exists by compactness and uniform strict positivity. Symmetrizing the design about $`1/2`$ preserves or improves the criterion by concavity. Approximate a symmetric maximizer by equally weighted reflected pairs and use (1) to get the lower bound with exact budget equality. Strict concavity in the function $`F_\pi`$ makes the maximizing function unique. Equal functions on the interval imply equal functions on the line by real analyticity, and equal threshold measures by the nonvanishing logistic characteristic function. The optimal measure is therefore unique.

A necessary and sufficient condition for optimality is

```math
H_\pi(\theta)=\int_0^1\frac{G^2l(G(x-\theta))}{F_\pi(x)}\,dx\le1
 \quad(0\le\theta\le1).
```

Differentiate toward an atom for necessity, and use $`\ln u\le u-1`$ for sufficiency. Equality holds on the support since the average over $`\pi`$ is one. The analytic function $`H_\pi`$ tends to zero at infinity, so this equality set is finite on the compact interval. Thus the fixed-gain optimal design always has **finite support**.

In fact a single central atom is optimal exactly when

```math
t=G/4,\qquad \tanh t\ \ge\ 2t/3 .
```

For this atom put $`q=\tanh(G(\theta-1/2)/2)`$, $`v=\tanh(G(x-1/2)/2)`$, $`u=\tanh t`$. The integrand of $`H_\pi`$ is $`(1-q^2)/(1-qv)^2`$. In its integrated even expansion the constant is one. For $`k\ge1`$ the coefficient of $`q^{2k}`$ has sign equal to that of

```math
(2k+1)A_k-(2k-1)A_{k-1}
 =u^{2k-1}\left(2\sum_{j\ge1}\frac{u^{2j}}{2k-1+2j}-1\right),\qquad
 A_k=\int_0^u\frac{v^{2k}}{1-v^2}\,dv .
```

The bracket decreases with $`k`$ and at $`k=1`$ equals $`2t/u-3`$. This proves both directions, by testing arbitrarily small nonzero $`q`$ if the first coefficient is positive.

## 5. Above linear gain

### Random thresholds and capacity

Every monotone binary unit can be sampled by an independent random threshold $`T_i`$ and the rule $`Y_i=\mathbf 1_{\{X>T_i\}}`$, ignoring endpoint equality events. Clip thresholds to $`[0,1]`$. Logistic units of positive gain have untruncated threshold density $`g_i l(g_i(t-\theta_i))`$, while a zero-gain unit uses the two endpoints with equal probabilities. Write $`T`$ for the whole array. Conditional on $`T`$, all response patterns are indexed by gaps in the sorted thresholds augmented by 0 and 1. Let $`p=(p_0,\ldots,p_N)`$ be the lengths, allowing zeros, with any fixed tie breaking. Since $`T`$ is independent of $`X`$,

```math
I\le I(X;Y,T)=\mathbb E H(p)\le\ln(N+1).
```

For $`\beta>1`$ take $`g_i=G`$, $`\theta_i=i/(N+1)`$, with exact firing balance. The deterministic threshold count $`J`$ is uniform on $`0,\ldots,N`$. The observed count $`\widehat J`$ satisfies $`\mathbb E|\widehat J-J|\le2N\ln 2/G=o(1)`$ by integrating individual error probabilities. An integer error with mean absolute value at most $`a`$ has entropy bounded by

```math
b(a)=(1+a)\ln(1+a)-a\ln a+\min(1,a)\ln 2,\qquad b(0)=0,
```

by comparison of its magnitude with a geometric distribution and coding the sign only if nonzero. Thus $`H(J\mid Y)=o(1)`$, proving the capacity statement.

### A lower bound on half loss for every additive optimizer

Assume $`I=\ln(N+1)-o(1)`$. For the half $`S`$ retain its thresholds, merging gaps across each discarded threshold. Write $`Z_i`$ for the number of original gaps in the resulting group of gap $`i`$, and $`p'`$ for the merged masses. The grouped uniform reference masses are $`Z_i/(N+1)`$ per group. Comparison with that reference gives

```math
H(p')\le\ln(N+1)-\sum_i p_i\ln Z_i,\qquad
 L_S\ge\mathbb E_T\sum_i p_i\ln Z_i-o(1). \tag{3}
```

For the second inequality bound the half information by lifting it with all of $`T`$.

Here is the averaging fact used twice below. Given any fixed ordering of all $`N`$ indices, or a list of $`m=N-o(N)`$ of them, the omitted thresholds to the left and right of gap $`i`$ run until the first retained threshold or a boundary. The sum of the two run lengths plus one is $`Z_i`$. Each one-sided tail at $`k`$ is at most $`2^{-k}`$ by sampling without replacement. For a gap away from the ends the two run lengths converge to independent geometric failure counts of parameter $`1/2`$. Thus the limiting law of $`Z_i`$ has probabilities $`j/2^{j+1}`$, $`j\ge1`$. The uniform average of $`\ln Z_i`$ over the list of gaps converges in $`L^1(S)`$ to $`c_*`$. Indeed, truncate both runs at a fixed $`R`$. Disjoint windows have joint laws converging uniformly to independent fair bits since the probability of any pattern on $`a`$ specified positions with $`h`$ retentions is $`(N/2)_{\underline h}(N/2)_{\underline{a-h}}/(N)_{\underline a}`$ in falling factorial notation. Overlapping windows and boundary gaps have vanishing proportion, so the variance of the average tends to zero. The geometric tails justify removing the truncation. The same conclusion holds for any fixed gap weights within $`o(1)`$ in total variation of uniform, since $`\sup_i\mathbb E_S\ln Z_i`$ is bounded.

Here $`\mathbb E_T\|p-\mathrm{unif}\|_1=o(1)`$ by Pinsker and $`\ln(N+1)-\mathbb E H(p)=o(1)`$. Apply the averaging fact conditional on $`T`$ and use Jensen for the absolute deviation. The right side of (3) converges to $`c_*`$ in $`L^1(S)`$.

### Recovering the matching upper bound without revealing thresholds

First, almost all units must have $`g_i/N`$ large. For each fixed $`A<\infty`$, the fraction with $`g_i\le AN`$ tends to zero. To prove this, call a threshold good if both its adjacent gaps have length in $`[(1-\epsilon)/(N+1),(1+\epsilon)/(N+1)]`$. For any fixed $`\epsilon>0`$ the expected fraction failing is $`o(1)`$ by the preceding spacing estimate. Condition now on all thresholds except one with $`g_i\le AN`$. A successful position must lie inside a gap of the other thresholds of length between $`2(1-\epsilon)/(N+1)`$ and $`2(1+\epsilon)/(N+1)`$, and its permissible subinterval has length at most $`2\epsilon/(N+1)`$. Endpoint atoms cannot succeed. For positive gain the density ratio anywhere in such a gap is bounded by $`e^{3A}`$ for $`\epsilon<1/2`$ since the absolute log derivative is at most $`g_i`$. The conditional success probability is therefore at most $`e^{3A}\epsilon/(1-\epsilon)`$ by summing over possible gaps. Choose $`\epsilon`$ making this less than $`1/2`$. This proves the assertion, including zero gain.

Choose $`A_N\uparrow\infty`$ sufficiently slowly that the list of fast units $`g_i>A_N N`$ has size $`m=N-o(N)`$. For these units the sum of expected deviations of their clipped thresholds from the nominal thresholds is at most $`2\ln 2/A_N=o(1)`$. The **deterministic** gap lengths $`q_i`$ of the fast list therefore satisfy

```math
\sum_{i=0}^m|q_i-1/(m+1)|=o(1).
```

Indeed deleting $`N-m`$ thresholds contracts the discrepancy from the correspondingly merged uniform spacing vector, which itself differs from equal spacings by at most $`2(N-m)/(N+1)`$ in $`\ell^1`$. Replacing thresholds by their nominal values costs at most twice the sum of displacements, because sorting on the line minimizes total absolute matching distance. Take expectations.

Discard from the stimulus interval the fast gaps deviating from $`1/(m+1)`$ by more than $`\epsilon_N/(m+1)`$, taking $`\epsilon_N\downarrow0`$ slowly enough that both the discarded fraction and mass go to zero. Under the uniform prior restricted to the rest, the fast gap index $`J`$ has entropy $`\ln(N+1)-o(1)`$ since its maximum mass is $`(1+o(1))/(m+1)`$. For every split the deterministic count $`J_S`$ of retained fast thresholds below the stimulus is the merged index. The observed count on those units differs from it by $`o(1)`$ in mean absolute error uniformly over splits, by the same integral bound divided by retained prior mass. Consequently the half information for this prior is at least $`H(J_S)-o(1)`$ by $`b(a)`$. Full information is at most $`\ln(N+1)`$ for this prior too. Hence

```math
L_S(\text{retained prior})\le H(J\mid J_S)+o(1)
 \le\sum_i\Pr(J=i)\ln Z_i+o(1).
```

The right side tends to $`c_*`$ in $`L^1(S)`$ by the averaging fact for the fast list. Conditioning on whether the prior was retained costs at most the binary entropy of the discarded mass, by the mutual information chain rule. The discarded prior itself has bounded average loss by Section 1. Combined with (3) this proves $`L^1(S)`$ convergence to $`c_*`$.

This proof explains the distinction in optimality assumptions. At very large allowed gains one could voluntarily use gain $`N^\alpha`$ for a fixed $`\alpha<1`$ and lose part of the leading coefficient. One can even take $`\alpha`$ tending slowly to one from below. By a diagonal choice of the midpoint constructions of Section 3 this gives leading optimality at $`\beta\ge1`$ and the one-bit split cost, while at $`\beta>1`$ additive optimality forces the different spacing constant.

## 6. Reproducible numerical comparisons

[check.py](check.py) gives $`G\simeq5.15135782`$ for the nonzero fixed-cap threshold in Section 4. It tests the central-atom sensitivity by quadrature. The split constant of Section 5 is about **2.57706255 bits** in total. For exact uniform deterministic gaps, an equal split makes the merged group lengths a uniformly random composition of $`N+1`$ into $`N/2+1`$ positive parts. Thus the first length has probability $`\binom{N-j}{N/2-1}/\binom{N}{N/2}`$ of being $`j`$. Weight by $`j/(N+1)`$, sum over parts and double for both halves. The code compares this with complete split enumeration through $`N=14`$.

For the midpoint design with $`G=\sqrt N`$, the estimated total split costs in bits at $`N=16,64,256,1024`$ are respectively $`0.669,0.886,0.961,0.988`$ using twelve random partitions per size. For common gain the count is sufficient by factorization of the likelihood. The check forms its probabilities by log-domain polynomial multiplication and integrates over the stimulus. It cross-checks against full response enumeration at small sizes. These examples illustrate the analytic results and are not used for limiting claims.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
