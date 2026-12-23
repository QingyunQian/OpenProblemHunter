# PC-90599 | The 0.70 milestone by a positive renewal calculation

There exists an even $`L_0`$ such that for every even $`L\ge L_0`$ and **every** $\beta\ge13973/20000=0.69865$ the Gibbs state is entangled. This proves the stronger of the two open entangled-side targets. It does not estimate the optimal separable-side endpoint. The [proposal discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/4198#issuecomment-7948704322) mentioned an unpublished 0.75 check.

Let $`M=\sum_i\sigma_i^z`$. A product state's sum of three total-spin variances in spin units is at least $L/2$ by the Bloch ball constraint. Concavity of variance extends this to all separable mixtures. Rotation invariance therefore certifies entanglement if $`\langle M^2\rangle/L<2/3`$, as in [the spin-squeezing criterion](https://arxiv.org/abs/0806.1048). We bound this observable directly, without assuming it monotone in temperature.

## Positive components

Drop the constant $L/4$ from $`H_L`$, leaving minus the sum of singlet projectors $`P_i`$. A diagonal sign on every other site changes $`P_i`$ to the projector on $`(|01\rangle+|10\rangle)/\sqrt2`$ and leaves $M$ unchanged. Use normalized trace. For an open interval of $n$ sites let $`a_n,v_n`$ be the weights in the series of $`\exp(\beta\sum P_i)`$ from words using **every** internal edge, without and with the insertion $`M_n^2`$. Include $`a_1=v_1=1`$. Distinct occupied components factor because shuffles cancel the exponential factorials. Spin reversal kills their linear insertions.

Write $`t=(e^\beta-1)/4`$. Then

$$
 0\le a_n\le t^{n-1},\qquad 0\le v_n\le n a_n .
$$

Here are details of the loop estimate (background in [Ueltschi](https://arxiv.org/abs/1211.4141)). Trace a length-$`k`$ word by closing the time direction. At each event pair its two lower strands and its two upper strands horizontally; spins on each such pair are opposite. Each closed loop has two colorings since every horizontal passage changes sublattice. A diagram with $c$ loops weighs $2^{c-n-k}$. Inserting an event changes the loop count by at most one. The first use of a path edge joins previously disjoint spatial components and decreases it by one. Thus each first use costs $1/4$ and other uses at most one. Summing all positive multiplicities per edge proves the first bound. On a ring using all edges the analogous bound is $4t^L$, since only $L-1$ joins are forced.

For the second bound orient each loop arbitrarily. Its spin at the observation cut equals a fair independent loop sign times its direction through that cut, since each horizontal passage reverses both. Its contribution to $`M_n`$ is thus that sign times its temporal winding. On the **open** interval each loop is a simple closed curve in an annulus and has winding $0$ or $\pm1$ (separate the two arcs at each event slightly). At most $n$ loops intersect the observation cut. Averaging signs proves the bound, coefficient by coefficient. For a fully occupied ring use only $M^2\le L^2$ on diagonal entries.

## Uniform thermodynamic limit

Set $`A(z)=\sum a_n z^n`$, $`V(z)=\sum v_n z^n`$. On the compact interval $`[13973/20000,3/2]`$ we have $`t<1`$. There is a simple positive root $`r<1`$ of $`A(r)=1`$, unique on its modulus circle since $`a_1,a_2>0`$. For words missing at least one edge the partition function and the $M^2$ numerator on a labeled ring are respectively

$$
 L[z^L]\log(1-A)^{-1},\qquad L[z^L]V/(1-A).
$$

Indeed an ordered list of $j$ blocks can start at $L$ sites and counts each decomposition $j$ times. Marking one block for the insertion cancels this divisor. This includes a single block with exactly one missing edge.

Consequently $\langle M^2\rangle/L$ converges uniformly to $`V(r)/(rA'(r))`$. To see uniformity, rescale $z=rw$. The functions are uniformly analytic on a disk larger than the unit disk by the geometric bounds. After dividing $`1-A(rw)`$ by $1-w$ the quotient has no zero on the closed unit disk. Compactness gives a common larger zero-free disk. Subtract the singular terms $`-\log(1-w)`$ and $`V(r)/(rA'(r)(1-w))`$ respectively and use Cauchy's estimate on a slightly smaller disk. The fully occupied errors are at most $4L^2t^L$ before rescaling and vanish uniformly. Thus a strict uniform margin suffices for one common $`L_0`$.

## Rational certificate

[check.py](check.py) uses Python 3 standard library integers and fractions. Run **python3 -I check.py** with assertions enabled. The quantity bounded above is

$$
 D=\sum_{n\ge1}(3v_n-2n a_n)r^{n-1}.
$$

For $n\le9$ it calculates integer traces of $`T_n^k`$, $`T_n=2\sum P_i`$, through $k=66$, separately by spin count. On each unlike neighboring pair the matrix adds the original and swapped strings. For the connected traces subtract the contribution from a first connected block of size $`i<n`$ and an arbitrary remaining interval, using $\binom{k}{j}$ shuffles and placing the variance on either part. The physical coefficients divide by $2^{n+k} k!$. The code checks positivity and the loop bound on these coefficients.

For the omitted orders the $`a_n`$ tail is bounded by the exponential tail at $`y=(n-1)\beta`$ using $`\|\sum P_i\|\le n-1`$ and positivity of each word's trace. The first neglected term divided by $1-y/68$ bounds that tail. For $`3v_n-2n a_n`$ use $n$ times this error as an upper bound. Enclose $r$ by bisection using the truncated $A$ below and adding these errors and $`z(tz)^9/(1-tz)`$ above. The root decreases with $\beta$. On each parameter interval evaluate positive and negative polynomial terms separately at the adverse endpoints and use the adverse powers of $r$. For $`q=t_{\rm upper}r_{\rm upper}`$ the remaining size tail in $D$ is bounded by

$$
 \sum_{n>9}n q^{n-1}=q^9(10-9q)/(1-q)^2 .
$$

All comparisons use rationals, including the exponential upper bounds. The completed run returned

    covered 13973/20000 through 3/2 in 15 intervals
    largest upper bound, rounded upwards to 1e-9: -7938 / 1000000000

Since $`A'(r)`$ is uniformly bounded, this gives the required strict margin.

Finally for $`\beta>3/2`$ use the infrared bound of [Björnberg and Ueltschi, Proposition 2.4 and Lemma 4.1](https://arxiv.org/pdf/2204.12896), as already noted in the proposal. Rotate one sublattice by $\pi$ around the second spin axis. The third-component mode at $\pi$ becomes the conserved uniform component of the original chain. The Duhamel and ordinary moments agree, and with nearest-neighbor coupling $1/2$ in the ordered-pair convention, $`\varepsilon(\pi)=2`$. This gives $`\langle M^2\rangle/L\le 1/\beta<2/3`$ for every even ring. Equality at the junction was covered by the certificate.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
