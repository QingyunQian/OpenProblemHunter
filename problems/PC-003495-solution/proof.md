# A sharp shared-information law for monotone sensory populations

Let $`Y`$ be all $`N`$ responses, $`N`$ even. Write $`S`$ for a uniform independent subset of size $`N/2`$. Information for a given partition means that the identities of the neurons are known. Thus $`I_S(A;B)`$ below is computed under a fixed split, $`A=Y_S,\ B=Y_{S^c}`$, and can then be averaged over $`S`$. All information is in bits.

Put $`\gamma=\min\{(1+\beta)/2,1\}`$. Under the constraints in the question,


```math
\sup I(X;Y)=\gamma\log_2 N+O(1),\qquad
 \sup E_S I_S(A;B)=\gamma\log_2 N+O(1).
```


More strongly, **for every encoder in the question**, with a universal additive constant,


```math
0\le I(X;Y)-E_S I_S(A;B)\le C. \tag{1}
```


The loss is also $`O_{\mathbb P}(1)`$ over the random split. Thus every sequence optimal to leading order has shared information $`\gamma\log_2 N+o(\log N)`$ in expectation and in probability at that scale. The half-log coefficient is exceeded exactly when $`\beta>0`$ for such encoders. There is no improvement in the leading coefficient beyond $`\beta=1`$.

### More precise results

* [Split constants and typical posterior widths](constants.md). For every leading optimizer the posterior log-width divided by $`\log N`$ tends in mean absolute deviation to $`-\gamma`$, for both the full population and a random half. For $`\beta<1`$ the shared-information loss tends to exactly **one bit** for every leading optimizer. For $`\beta>1`$ it tends to about **2.57706 bits** if the full information is within $`o(1)`$ of capacity. The two optimality requirements are distinguished in the proof.
* [The linear gain case](critical.md). At $`\beta=1`$ the additive capacity constant has converging bounds from finite threshold designs. A one-sided derivative gives the best additive shared constant under additive full-population optimality.

## 1. A metric partition

Write $`p_i(x)`$ for the firing probabilities, $`v_i(x)=(\sqrt{p_i(x)},\sqrt{1-p_i(x)})`$ and


```math
D(x,y)=\sum_i \|v_i(x)-v_i(y)\|^2 .
```


This is a sum of squared Hellinger distances in the convention without a factor $`1/2`$. It is **superadditive along ordered intervals**: for $`x\le y\le z`$ the two successive increments of each coordinate of $`v_i`$ have the same sign. Starting at zero, cut an interval each time $`D`$ from its left endpoint reaches 1. Stop at one, allowing a shorter final interval. Denote the cell index by $`J`$, the number of cells by $`m`$. Endpoint assignments have zero probability. The partition is finite since $`D(0,1)\le 2N`$.

There is little information left inside a cell. For one neuron let $`l,u`$ be its endpoint probabilities, $`s=l+u`$ and $`p\in[l,u]`$. Relative entropy in nats to the Bernoulli law of mean $`s/2`$ satisfies


```math
D_{\rm KL}(p\Vert s/2)
 \le\frac{(p-s/2)^2}{(s/2)(1-s/2)}
 \le\frac{(u-l)^2}{s(2-s)}
 \le(\sqrt u-\sqrt l)^2+(\sqrt{1-u}-\sqrt{1-l})^2 .
```


The first bound uses $`\log r\le r-1`$, the last uses $`(\sqrt u+\sqrt l)^2\le2s`$ and its complement. Conditional independence allows summation to a product reference law for the cell, bounding conditional mutual information because the marginal law minimizes expected KL. Hence


```math
I(X;Y)\le H(J)+1/\ln 2. \tag{2}
```


## 2. A half population localizes the cell

The following argument works also for any interval partition in which every **interior** cell has endpoint distance $`D\ge c>0`$, with constants depending only on $`c`$.

For every pair of cells $`i<j`$ at distance $`j-i\ge2`$ compare their nearest endpoints $`x`$ (right endpoint of $`i`$), $`y`$ (left endpoint of $`j`$). Use the likelihood-ratio test of those two values with equal prior odds on the observed half. Its decision for the right cell is increasing in the observed bits by monotonicity of the probabilities. Under the natural coupling by independent uniforms, its error throughout either cell is no greater than at the corresponding endpoint. Each endpoint error is bounded by the affinity, since on a wrong decision the true likelihood is at most the geometric mean of the two. For the fixed split this affinity equals


```math
\prod_{l\in S}(1-D_l(x,y)/2),\qquad D_l=\|v_l(x)-v_l(y)\|^2.
```


To average, pair the indices uniformly at random and take one independent fair choice per pair. This is exactly a uniform equal split. Given the pairing the expected product is at most


```math
\prod_{\{l,k\}}\left(1-\frac{D_l+D_k}{4}\right)
 \le \exp[-D(x,y)/4]\le \exp[-c(j-i-1)/4].
```


For neighboring cells use any tie rule selecting a winner. Score each cell by the largest index distance to a cell defeating it, zero if none. Choose $`\widehat J`$ minimizing this score with deterministic tie breaking. Its distance from the true cell cannot exceed the true cell's score: in their direct contest one of them loses and the selected score is no larger. Thus, uniformly in the stimulus, averaging over the observed half and its responses,


```math
\Pr(|\widehat J-J|\ge r\mid X=x)
 \le 2\sum_{k\ge r}e^{-c(k-1)/4}\quad (r\ge 2).
```


In particular the index error has bounded second moment and bounded entropy (compare to a reference distribution proportional to $`2^{-|k|}`$ on the integers). For the original partition $`c=1`$. Since $`S`$ is independent of $`X`$,


```math
E_S I(X;Y_S)\ge I(J;Y_S,S)\ge H(J)-O(1).
```


Combining with (2), the expected loss on discarding either half is bounded by an absolute constant. At each split, conditional independence gives exactly


```math
I_S(A;B)=I(X;A)+I(X;B)-I(X;Y).
```


Thus the loss in (1) is the sum of two nonnegative half-population losses. Markov's inequality gives the probability assertion. The argument through here used only continuous monotone probabilities and conditional independence, with probabilities strictly between zero and one as in the question.

## 3. Upper bound with the gain cap

The squared chord partition gives $`m-1\le 2N`$. Also each full cell consumes at least one unit of arc length of the joint vector $`v=(v_i)_i`$. The logistic derivative gives


```math
m-1\le\int_0^1\|v'(x)\|\,dx
 \le \frac12\left(\sum_i\int_0^1 g_i^2p_i(1-p_i)\,dx\right)^{1/2}
 =\frac12\left(\sum_i g_i[p_i(1)-p_i(0)]\right)^{1/2}
 \le \tfrac12\sqrt{g_0 N^{1+\beta}}.
```


Apply (2) with $`H(J)\le\log_2 m`$. This bound does not even need the firing budget.

## 4. A realizing family and posterior precision in stimulus units

Choose thresholds $`(i-1/2)/N`$ and common gain
$`g=\min(g_0,1)N^{\min(\beta,1)}`$. Reflection in $`1/2`$ pairs complementary probabilities, so the average firing probability is exactly $`1/2`$. Partition into $`M=\lfloor\sqrt{Ng}\rfloor`$ equal cells for all sufficiently large $`N`$. Every such cell has $`D\ge c(g_0)>0`$, uniformly in $`N`$:

* If $`g\ge1`$, at the left endpoint $`x`$ there are at least $`\lfloor N/g\rfloor\ge N/(2g)`$ thresholds within $`1/g`$ of $`x`$ in the stimulus interval. Across the cell the logistic argument of each stays within absolute value 3, since $`g/M\le2`$. Each probability increases by at least a constant times $`g/M`$, and its squared root-vector change is at least one quarter of the squared probability change. Summing gives the claim.
* For $`g<1`$ all $`N`$ thresholds work with the same derivative argument and the lower bound is a constant times $`g`$, bounded away from zero for fixed $`g_0`$.

Section 2 now yields at least $`\log_2 M-O(1)`$ bits on a random half on average, hence also on the whole population. Using the decoded midpoint gives mean squared error $`O(M^{-2})`$ for either random half (averaged over splits) and for the whole population by ignoring half. The posterior mean does at least as well. Conversely the Gaussian maximum entropy bound and Jensen give, for any of these experiments with data $`W`$ (include the split if random),


```math
E\,{\rm Var}(X\mid W)\ge (2\pi e)^{-1}2^{-2I(X;W)}
```


because the prior has differential entropy zero in the original units. Thus the root mean posterior variance in this construction is $`\Theta(N^{-\gamma})`$.

For **all** leading optimizers the entropy width $`2^{h(X\mid W)}`$ is $`N^{-\gamma+o(1)}`$ by definition. The same leading power holds for the **geometric mean** posterior standard deviation. Indeed each posterior has a log-concave density on $`[0,1]`$, by the logistic likelihood. If its maximum is $`L`$, entropy is at least $`-\log_2 L`$. On each side of a mode, by distance $`2/L`$ the density must have fallen to at most $`L/2`$ or the support has ended. Log-concavity then gives an exponential tail on scale $`1/L`$ and hence standard deviation at most a universal constant divided by $`L`$ (integrate the second moment around the mode). Together with the Gaussian upper entropy bound this identifies entropy with log standard deviation up to a universal additive constant. Averaging gives the assertion, without asserting a uniform pointwise resolution for every optimal design.

This mechanism sharpens the encoding as $`N`$ grows, with the stimulus interval and prior unchanged. The latent-variable half-log discussion in the source does not by itself control this changing observation channel.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
