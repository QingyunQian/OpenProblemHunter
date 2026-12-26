# A continuous anisotropic uncertainty principle for the unreflected carpets at every real scale

## Statement

Let $`D=\operatorname{diag}(M_1,M_2)`$ with $`M_1>M_2\ge 2`$, $`\alpha=\log M_2/\log M_1`$. Write $`X,Y`$ for the closed carpets with alphabets $`A,B`$, using all infinite permitted digit expansions. Let $`h_1=h`$, $`h_2=h^\alpha`$ and use precisely the rectangular neighborhoods and transform in PC-7759.

**Theorem.** For nonempty alphabets the estimate

```math
 \|1_{Y_h}{\cal F}_h1_{X_h}\|_{2\to 2}\le C h^\beta,\qquad \beta>0
 \tag{1}
```

holds at all sufficiently small real scales if and only if

* both alphabets are proper subsets of the digit rectangle, and
* neither carpet's alphabet has a full row paired with a full column of the other.

This resolves the unreflected problem for genuine carpets. Compare the discrete result and the continuous question in [Jin, Zhang and Zhang](https://arxiv.org/pdf/2606.23160), especially Remark 4.3. The proof does not assume the continuous estimate follows from the discrete one.

The operators for $`X,Y`$ and $`Y,X`$ have equal norms by transposition. If $`B`$ is full, place a normalized rectangle of side lengths $`h_i`$ around any point of $`X`$. The transformed modulus is $`|\operatorname{sinc}\xi_1\operatorname{sinc}\xi_2|`$, where $`\operatorname{sinc}s=\sin(\pi s)/(\pi s)`$. Its norm on the unit square is bounded below independently of the scale. This case really can satisfy the question's two exclusions, for instance with $`A`$ a singleton. If there is instead a horizontal segment of length one in $`X`$ and a vertical one in $`Y`$, use a normalized packet on $`[0,1]`$ times an interval of length $`h_2`$ centered at the horizontal segment's height. Modulate in the first variable to the vertical segment's abscissa $`\xi_0`$. On $`|\xi_1-\xi_0|\le h_1/2`$, $`0\le\xi_2\le 1/2`$ its transformed modulus is at least $`h_1^{-1/2}(2/\pi)^2`$. A full row or column realizes the corresponding segment by repeating its fixed digit. This proves necessity.

## 1. A consequence of failure at real scales

Write $`\bar Y`$ for the image of $`Y`$ in $`\mathbb T^2`$. For a two-sided allowed digit sequence $`\omega\in A^{\mathbb Z}`$ write

```math
 d_{i,r}(\omega)=\sum_{a=1}^\infty M_i^{-a}\omega_{i,a-r}\in[0,1],
 \qquad i=1,2,\quad r\in\mathbb Z .
```

Here $`\omega_{i,l}`$ denotes coordinate $`i`$ of the pair at index $`l`$. Values zero and one are retained as possible expansions and identified only in congruences.

**Extraction lemma.** If (1) fails, there exist constants $`1\le t_i\le M_i`$ and random variables $`u(n)\in\mathbb C,\ \omega^{(n)}\in A^{\mathbb Z}`$ for $`n\in\mathbb Z^2`$ with the following properties.

1. Almost surely $`u(0)=1`$, $`u`$ grows at most polynomially, and the distribution
```math
 U(\theta)=\sum_n u(n)e^{-2\pi i n\cdot\theta}
 \quad\text{has support in }\bar Y .
 \tag{2}
```
2. The law $`\mu`$ of $`\omega=\omega^{(0)}`$ is shift invariant. For any property holding $`\mu`$-almost surely, almost surely it holds for every $`\omega^{(n)}`$ with $`u(n)\ne0`$.
3. Almost surely, for every such $`n`$ and every $`r`$,
```math
 d_{i,r}(\omega^{(n)})\equiv d_{i,r}(\omega)+\frac{n_i}{t_i M_i^r}\pmod1 .
 \tag{3}
```

The dilation in (3) absorbs the arbitrary mantissa of the real scale. Only the marginal digit law is asserted to be stationary.

### Proof of the lemma

Failure yields $`h\downarrow0`$ along which the norm is $`e^{-o(k)}`$, with $`k=\lfloor\log_{M_1}h^{-1}\rfloor`$. Write $`T=\operatorname{diag}(M_i^{-k}/h_i)`$ and pass to a subsequence with diagonal entries tending to $`t_i`$. Use the adjoint in (1) to obtain a unit vector of ordinary Fourier support in $`\operatorname{diag}(h_i^{-1})Y_h`$ and norm at least $`e^{-o(k)}`$ on $`X_h`$. Dilate its spatial argument by $`T^{-1}`$, normalizing in $`L^2`$. The resulting unit vector $`f`$ has

```math
 \operatorname{supp}\widehat f\subset D^kY+[-1,1]^2,\qquad
 \|1_E f\|_2\ge e^{-o(k)},\qquad E=TX+D^{-k}[-1,1]^2 .
```

All Fourier transforms here use cycles, with the negative sign in the exponent.

**Gradual restriction in space.** Choose a nonnegative Schwartz kernel $`K`$ of integral one with compact Fourier support, for example a normalized squared modulus of a bandlimited Schwartz function. Set $`K_l(z)=\det(D)^l K(D^l z)`$, $`Q=[-1,1]^2`$, and

```math
 a_l=K_l*1_{E+D^{w-l}Q},\qquad
 f_l=f\prod_{s=1}^l a_s,\qquad 1\le l\le k,\quad f_0=f .
```

Take an integer $`w\to\infty`$ sufficiently slowly with $`w=o(k)`$ and $`w\,|\log\|1_E f\|_2|/k\to0`$. Each multiplier lies in $`[0,1]`$, is at least $`1-\epsilon_w`$ on $`E`$ and at most $`\epsilon_w`$ off $`E+2D^{w-l}Q`$, where $`\epsilon_w=\int_{\mathbb R^2\setminus D^w Q}K`$ decays exponentially or faster in $`w`$. Consequently

```math
 \sum_{l=1}^k \log\frac{\|f_{l-1}\|_2}{\|f_l\|_2}=o(k/w),\qquad
 \operatorname{supp}\widehat f_l\subset D^kY+C D^l Q .
 \tag{4}
```

The frequency bound follows by adding geometric sums of the multiplier bandwidths.

Choose $`j`$ uniformly from $`[4w,k-4w]\cap\mathbb Z`$. Put $`F_j=f_{j-2w}/\|f_{j-2w}\|_2`$. By counting appearances in the sum (4), the expected log loss from $`j-2w`$ through $`j+2w`$ is $`o(1)`$. Thus the expected fraction of squared norm lost is $`o(1)`$ as well. In particular

```math
 E_j\int_{\mathbb R^2\setminus(E+2D^{-j-w}Q)}
     |F_j(z)|^2 dz=o(1).
 \tag{5}
```

Indeed, the last multiplier alone is at most $`\epsilon_w`$ there. Also $`E_j\||F_j|^2-|F_{j+1}|^2\|_1=o(1)`$, by monotonicity before normalization (at most twice the fractional squared loss). The definition extends to the extra endpoint here.

**Sampling and stationarity.** Choose a representative $`x(z)\in X`$, with an allowed expansion, independently of $`j`$ for each fixed $`k`$. Use the largest $`0\le l\le k`$ for which $`z\in TX+D^{-l} Q`$ and choose a witnessing expansion, or any fixed expansion if none exists. Such a measurable choice follows by successively choosing the first admissible digit whose closed cylinder still admits a witness. Condition (5) implies
$`D^j(z-Tx(z))\to0`$ in probability for $`z`$ sampled from $`|F_j|^2dz`$, since except on an event of vanishing probability one can take at least $`l=j+w-2`$.

Use that sampling rule, put $`z_n=z+D^{-j}n`$, and record

```math
 u_k(n)=F_j(z_n)/F_j(z),\qquad
 \omega_k^{(n)}=\text{expansion of }x(z_n)\text{ with digit }j+1\text{ at index }1 .
```

Pad the left side by any allowed pair. The denominator is nonzero almost surely. Compact Fourier support gives continuous representatives. For every fixed $`n`$ and any nonnegative test $`H(j,z)`$, changing variables gives

```math
 E[|u_k(n)|^2 H(j,z_n)]\le E[H(j,z)] .
 \tag{6}
```

In particular all second moments are at most one. The joint laws are tight in the countable product topology, by imposing coordinate bounds with summable exceptional probabilities. Take a weakly converging subsequence. Its limit has $`u(0)=1`$ and $`E|u(n)|^2\le1`$, hence polynomial growth almost surely by summing with weights $`(1+|n|)^{-4}`$. The central digit law is stationary, since replacing $`j`$ by $`j+1`$ shifts the digits and the average change of sampling density tends to zero, with negligible end effects. Taking bounded continuous digit tests in (6) and truncating $`|u_k(n)|^2`$ gives the measure inequality
$`E[|u(n)|^2 1_{\omega^{(n)}\in\cdot}]\le\mu`$, proving property 2.

For each fixed $`r`$ the coded fraction $`d_{i,r}`$ is continuous in the digit sequence and, modulo one, equals the $`i`$-th coordinate of $`D^{j-r}x(z_n)`$ for large $`j`$. The approximation error for $`z`$ above vanishes in probability. By (6) the same holds at $`z_n`$ on $`|u_k(n)|>\varepsilon`$ for any fixed $`\varepsilon>0`$. Subtracting the scaled positions and passing to the limit yields (3), first away from zero amplitude and then on its entire nonzero set.

Finally the sampled Fourier series at finite $`k`$ has distributional support in $`D^{-j}\operatorname{supp}\widehat F_j`$ modulo the integer lattice. This follows directly by inserting Fourier inversion against a smooth torus test and summing its absolutely summable Fourier coefficients. By (4) the support lies within $`CD^{-2w}Q`$ of $`\bar Y`$, since $`D^{k-j}`$ shifts the carpet digits. For any smooth test away from $`\bar Y`$ the limit pairing vanishes: truncate its coefficient sum first, using the uniform first moment bound to control the tail. A countable dense set of such tests on a compact exhaustion of the complement proves (2) almost surely. This finishes the extraction.

## 2. Two gap tests

We give the uncertainty argument for polynomially bounded coefficients, so no assertion of square summability of the limiting sequence is required.

**One-dimensional test.** Suppose a circle distribution with coefficients $`b(l)`$ in the negative-exponential convention vanishes on an open arc $`J`$. Suppose that along unbounded integers $`L`$, among $`|l|\le L`$ only $`O(L^{1-\delta})`$ entries can be nonzero for some $`\delta>0`$. Then all coefficients vanish.

Here is also the version with small errors used below. To test $`b(0)`$, form the polynomial
$`P(v)=\prod_{l\in E_L\setminus\{0\}}(1-v/l)`$
where $`E_L`$ is the list of possible nonzero entries in the window. There is a smooth test supported in $`J`$ with Fourier coefficients

```math
 e^{-2\pi i l a} P(l)\widehat\varphi(l/L)^L .
 \tag{7}
```

Take a smooth probability bump $`\varphi`$ supported in a sufficiently small interval about zero on the line. Convolve $`L`$ copies of its dilation to width $`1/L`$, translate to an interior point $`a`$ of $`J`$, periodize and apply $`P((2\pi i)^{-1}\partial)`$. The coefficient at zero is one. Within the window the weights are bounded by $`\exp(O(L^{1-\delta}\log L))`$. Outside, the sum of their moduli times any fixed polynomial weight is $`O(e^{-cL})`$. Indeed $`|P(l)|\le(1+|l|)^{O(L^{1-\delta})}`$, whereas $`|\widehat\varphi(v)|\le e^{-c_0}|v|^{-c_1}`$ for $`|v|\ge1`$ with positive constants, by strict inequality away from zero and rapid decay. Pairing with (7) forces $`b(0)=0`$. Translating the target index by a fixed amount uses modulation and a slightly smaller window. The same estimates force the tested coefficient to tend to zero for a varying family with a uniform polynomial bound and off-list errors $`O(e^{-c'L})`$ in the window.

**Vertical test.** Suppose $`U`$ satisfies (2) and for unbounded $`R`$ there are $`L\to\infty`$, $`L=o(R)`$, such that

```math
 \#\{n_2: |n_2|\le L,\ \exists |n_1|\le R,\ u(n_1,n_2)\ne0\}
 \le C L^{1-\delta}.
 \tag{8}
```

Then $`U`$ is supported over just those first coordinates $`\xi`$ with $`\{\xi\}\times\mathbb T\subset\bar Y`$.

To see this, take an open rectangle $`I\times J`$ missing $`\bar Y`$ and any smooth $`\chi`$ compactly supported in $`I`$. Convolve $`\chi`$ in the first variable with $`R`$ copies of the small bump of width $`1/R`$ above, using integer $`R`$ and keeping the support in $`I`$. Denote the result by $`\chi_R`$. It tends to $`\chi`$ smoothly by choosing the bump even (its convolution has variance $`O(1/R)`$). Its coefficients have uniform rapid decay and their polynomially weighted tail for $`|l|>R/2`$ is $`O(e^{-cR})`$.

Fix any first Fourier index. The corresponding second-variable distribution of $`\chi_R U`$ vanishes on $`J`$. Its coefficients are uniformly polynomially bounded. In the window of (8) all but the listed second indices have size $`O(e^{-c'R})`$, by convolution in the first index and the tail estimate. The preceding test, also for any fixed translated target, implies every coefficient of $`\chi U`$ vanishes. This removes the whole strip over $`I`$. Such strips cover the complement of the claimed set.

We will also use the simpler observation that if all first indices occurring anywhere in $`u`$ number at most $`O(L^{1-\delta})`$ in $`[-L,L]`$, and $`\bar Y`$ contains no horizontal circle, then $`u=0`$. For each second coordinate choose a missing rectangle $`I\times J`$ about it in that coordinate. Test $`U`$ against an arbitrary smooth function supported in $`J`$ in the second variable. The resulting first-variable distribution has the same sparsity and vanishes on $`I`$. The one-dimensional test removes it. These arcs $`J`$ cover the circle.

## 3. Digit counts and the contradiction

Assume both alphabets are proper and the two forbidden pairings are absent. We use the lemma's random objects, working on their probability-one sets. A carpet without full rows contains no horizontal circle on the torus: at fixed second coordinate there are at most two expansions, and for each one the first-coordinate choices through depth $`m`$ cover at most $`(M_1-1)^m`$ intervals of length $`M_1^{-m}`$. The corresponding vertical statement holds too. In particular this argument treats boundary expansions.

We record two counting rules from (3). At depth $`b`$, the digit positions of $`d_{i,b}(\omega^{(n)})`$ from 1 to $`b`$ are $`1-b,\ldots,0`$ in the sequence. Each closed interval of length $`M_i^{-b}`$ modulo one allows at most a bounded number of integer $`n_i`$ with $`|n_i|\le M_i^b`$, by (3) and $`1\le t_i\le M_i`$. When an index ranges over $`|n_i|\le R`$, all possible fractions lie on a circular arc of length at most $`2R/(t_i M_i^b)`$ if this is below one. We always count covering intervals with their endpoints.

If $`A`$ has no full row, then in each fixed row $`n_2`$ of the array $`u`$ there are $`O(L^{1-\delta_1})`$ possible first indices of modulus at most $`L`$, with a uniform $`\delta_1>0`$. Indeed take $`b=\lceil\log_{M_1}L\rceil`$. Equation (3) fixes the second-coordinate fraction modulo one, hence at most two expansions. Each restricts the first-digit choices to at most $`(M_1-1)^b`$ prefixes, and the first counting rule applies.

Consequently **(8) is impossible if either $`B`$ lacks full columns or $`A`$ lacks full rows**. In the former case the vertical test leaves empty support. In the latter, since $`B`$ is proper, there is a missing open rectangle in $`\bar Y`$. The vertical test removes an entire open first-coordinate strip, so every fixed row of $`u`$ has a common spectral gap. Row sparsity and the one-dimensional test give $`u=0`$. Both conclusions violate $`u(0)=1`$.

Fix once and for all $`\alpha<\gamma<1`$. We seek (8) at

```math
 b=\lfloor\gamma\log_{M_2}R\rfloor,\qquad
 L=M_2^b,\qquad c=\lceil\log_{M_1}R\rceil .
 \tag{9}
```

Then $`b-c`$ is a positive fraction of $`b`$ for large $`R`$, while $`L=o(R)`$. This is where the strict inequality between the two bases is used.

### First case: both alphabets lack full columns, or one lacks both full rows and full columns

Transpose if necessary so $`A`$ has no full column and either $`B`$ has no full column or $`A`$ has no full row. For $`|n_1|\le R`$ the second counting rule allows only a bounded number of first-coordinate prefixes of length $`b-c`$ in $`d_{1,b}(\omega^{(n)})`$. In fact the arc length is at most $`2M_1^{-(b-c)}`$. For each prefix the corresponding second-coordinate choices through depth $`b`$ number at most
$`(M_2-1)^{b-c}M_2^c`$,
since no column is full. The first counting rule in coordinate two gives (8), a contradiction.

### Second case: both alphabets lack full rows

This covers all remaining possibilities under the exclusions. The obstruction to the previous count is that the central sequence could visit many full columns of $`A`$. We distinguish two possibilities for its stationary law.

Call position $`r`$ good at tolerance $`\varepsilon>0`$ if $`\omega_{1,1-r}`$ labels a nonfull column of $`A`$ and $`d_{1,r}(\omega)`$ has distance at least $`\varepsilon`$ from the grid $`\{a/M_1:0\le a\le M_1\}`$.

Suppose this has positive probability $`p`$ for some tolerance, independent of $`r`$ by stationarity. Choose a fixed integer $`d`$ such that $`M_1^{-d}<\varepsilon`$. For integers $`R\to\infty`$ count the fraction of good $`r`$ in $`[c+d,b]`$, with (9). Its expectation is $`p`$ for every sufficiently large $`R`$. Since the fractions lie in $`[0,1]`$, the expected limsup is at least $`p`$. Thus on an event of positive probability there are arbitrarily large $`R`$ with at least a fixed positive fraction of $`b`$ good positions. No ergodicity or independence is required.

At each such position, for all $`|n_1|\le R`$ with $`u(n)\ne0`$, (3) moves the fraction by at most $`M_1^{-d}`$. It forces exactly the central first digit at that position, without a carry. Each good position therefore removes at least one fixed second digit at place $`b-r+1`$ in $`d_{2,b}(\omega^{(n)})`$ simultaneously for **every** such $`n`$. If there are $`m`$ good positions, there are at most
$`M_2^b(1-1/M_2)^m`$
second-coordinate intervals at depth $`b`$. Again this proves (8) on the event, impossible because $`A`$ has no full row.

It remains that good positions have probability zero for every rational positive tolerance. Almost surely, if any nonfull column occurs, its fraction is exactly on a grid boundary. Its subsequent first digits are then all zero or all $`M_1-1`$. By stationarity an eventually constant right tail is almost surely constant throughout the two-sided sequence on this event. More explicitly, for either fixed extreme digit let $`E`$ be the event of being eventually that digit. It is shift invariant. The probability of $`E`$ and a different digit at index $`l`$ is independent of $`l`$ and tends to zero as $`l\to+\infty`$. Take the countable union over $`l`$.

Thus almost surely the first digits either all label full columns or form a constant extreme sequence. By property 2 of the lemma this statement holds simultaneously for all nonzero entries $`u(n)`$, including neighbors across expansion boundaries. The number $`q`$ of full columns of $`A`$ is strictly below $`M_1`$ by properness. At any depth $`m`$ the possible first-coordinate fractions $`d_{1,m}(\omega^{(n)})`$ lie in at most $`q^m+2`$ intervals of length $`M_1^{-m}`$, regardless of $`n_2`$. Hence the projection of the entire support of $`u`$ to the first index has power-saving sparsity in $`[-L,L]`$, taking $`m=\lceil\log_{M_1}L\rceil`$. Since $`B`$ has no full row, the final observation in Section 2 gives the last contradiction.

Failure of every positive power has therefore been excluded, which proves (1). The constants need not be uniform over changing bases or digit sets. In particular, the compactness proof supplies no numerical value of the best exponent.

## Checks

The [finite checks](check.py) include a nontrivial full-column example with a nonintegral diagonal dilation, direct counting of the forced binary digits with closed endpoints, exact interpolation zeros and a packet test for the full alphabet. The exponent proof uses none of their numerical values.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
