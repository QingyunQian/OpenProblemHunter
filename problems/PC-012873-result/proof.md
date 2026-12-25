# A sharp two-design gate threshold and logarithmically many optimized connected blocks on the path

Path scaling in Conjecture 4 at order two, plus the lower bound for all fixed higher orders.

For fixed local dimension $`q`$ and fixed relative error, the first two-design time in gates is $`(n-1)(\gamma^{-1}\log n+O(1))`$ where $`\gamma=1-2q/(q^2+1)`$. At this time the mean maximum number of connected blocks over equivalent schedules is $`\Theta(\log n)`$. The lower bound applies at all orders $`t\ge2`$.

## The path at order two

Write $`N=n-1`$, $`a=1/q`$, $`b=2a/(1+a^2)`$ and $`\gamma=1-b`$. First insert independent one-site two-copy Haar twirls at the input. This pinches and completely mixes the two swap sectors of dimensions $`q(q\pm1)/2`$. A two-site Haar twirl does the same within each pair total sign, by symmetric and antisymmetric decomposition. It resamples the two signs conditional on their product, from single-site weights proportional to $`1\pm a`$.

For signs $`z_j`$ set $`x_0=1`$, $`x_j=\prod_{i\le j}z_i`$. Conditional on the invariant endpoint $`x_n`$ the equilibrium law $`\pi`$ is proportional to $`\prod_{j=1}^n(1+a x_{j-1}x_j)`$. Updating edge $`j`$ refreshes only $`x_j`$ with mean $`b(x_{j-1}+x_{j+1})/2`$. Write $`P`$ for the uniform mixture of these conditional expectations. The global Haar channel resamples from $`\pi`$. For this pinched channel CP comparison is pointwise comparison of $`P^s(x,y)/\pi(y)`$ with one: the measure-and-prepare maps for distinct sector pairs have orthogonal positive Choi supports. The same comparison is necessary without pinching by testing the mixed sector inputs.

### Lower bound

In the plus endpoint sector set $`f_j=x_j-\pi x_j`$. Their covariance matrix has bounded norm. The unconditioned Markov chain has $`\mathbb E x_i x_j=a^{|i-j|}`$ and the conditioning tilt $`(1+a x_N)/(1+a^n)`$ is bounded. Apply the row-sum bound before centering. Thus the sum of $`|f_j\rangle\langle f_j|`$ on $`L^2(\pi)`$ also has bounded norm. Starting at all plus, the vector of expected deviations evolves by the linear update with zero boundary deviations. All initial deviations are uniformly positive since $`\pi x_j=(a^j+a^{n-j})/(1+a^n)`$. Positivity and comparison with the first sine mode give

```math
(P^u f_j)(+) \ge c_q\sin(\pi j/n)(1-(1-b\cos(\pi/n))/N)^u .
```

By reversibility, $`P^{2u}(+,+)/\pi(+)-1`$ equals the squared $`L^2(\pi)`$ distance of the density at time $`u`$ from one. It is at least a constant times the sum of squares above, hence at least $`c'_q n(1-(1-b\cos(\pi/n))/N)^{2u}`$. Rounding a candidate time up to even preserves comparison and proves the lower bound up to additive $`O_q(N)`$.

### Upper bound allowing frozen coordinates

Suppose $`r>0`$ edge coordinates are allowed to update. Fix the remaining $`d=N-r`$ interior spins. Conditional equilibrium factors into bridges. The operator on free spins is a positive self-adjoint average of projections. Degree-at-most-$`k`$ multilinear polynomials are invariant. Modulo smaller degrees each degree-$`k`$ monomial is unchanged on the $`r-k`$ outside updates. On a hit the absolute sum of coefficients is at most $`b`$. Thus the degree-$`k`$ orthogonal difference space has spectral radius at most $`1-k\gamma/r`$, by the column-sum bound on the quotient.

For point evaluation drop each right boundary weight in these bridges. In the resulting product law an orthonormal polynomial basis consists of subset products of $`e_j=(x_j-a x_{j-1})/\sqrt{1-a^2}`$ at free sites. Integrate the latest factor first using conditional mean zero and conditional second moment one. Products of at most $`k`$ factors span the degree-at-most-$`k`$ polynomials by dimension. Each factor is bounded by $`C=\sqrt{(1+a)/(1-a)}`$. Restoring each right boundary changes density by factors between $`C^{-2}`$ and $`C^2`$. With $`L\le d+1`$ bridges, squared evaluation norm on degree at most $`k`$ is bounded by $`C^{2L}\sum_{j=0}^k\binom rj C^{2j}`$ by taking the supremum over the unit ball. Spectral expansion and Cauchy–Schwarz now bound the absolute pointwise relative error after $`s`$ allowed updates by

```math
C^{2L}\sum_{k=1}^r z^k\sum_{j=0}^k\binom rj C^{2j}
 \le C^{2L}\frac{(1+C^2z)^r-1+z}{1-z},\qquad z=e^{-\gamma s/r}.
```

For $`s\ge N(\log n+B)/\gamma`$, $`B\ge0`$, this is $`O_q(C^{2L}e^{-B})`$. Without frozen edges $`L=1`$. Converting a conditional bound to the full reference costs at most a fixed factor to power $`d`$, since the probability of any spin value given all the others is at least $`(1-b)/2`$. Thus the restricted pinched channel is CP dominated by $`C_1^{d+1}`$ times global Haar for a constant depending only on $`q`$.

### Removing the input twirls

Let $`\Phi_w`$ denote a word channel and $`R`$ the product of the one-site twirls. On touched sites the input twirl is absorbed by the first incident gate. On a missed site the identity channel is CP dominated by $`C_2`$ times the local twirl: the Choi vector of the identity belongs to the support of the twirl Choi matrix by continuity and full support of Haar. This finite constant depends only on $`q`$. If $`k`$ sites were missed then $`\Phi_w\le_{\rm CP} C_2^k\Phi_w R`$, with equality for $`k=0`$.

An upper bound in CP order for either sign of the correction is the average of $`(C_2^k+1){\bf1}_{k>0}\Phi_wR`$. Bound the prefactor by $`\sum_{\varnothing\ne S\subset\mathrm{missed}}(2C_2)^{|S|}`$ with $`C_2\ge1`$. Avoiding $`S`$ deletes $`d`$ incident edges, with $`|S|\le d\le2|S|`$ for proper nonempty subsets on a path by counting runs. The probability is at most $`e^{-ds/N}`$. Conditional draws are uniform on the remaining edges, so the frozen bound applies. If none remain the event is impossible. The correction relative to Haar is at most

```math
C_1[(1+2C_2 C_1^2 e^{-s/N})^n-1]=o(1)
```

since $`\gamma<1`$. Choose $`B`$ large to prove the two-design threshold. At higher orders the lower bound persists by inserting normalized identities in unused copies and tracing them out, both CP operations.

## A schedule lower bound

For any fixed $`A>1`$, at $`s=\lfloor AN\log n\rfloor`$ one can form $`c_A\log n`$ connected blocks with probability tending to one. Partially order the gates by word order on equal or adjacent edges and transitive closure. Linear extensions are equivalent by swaps of incomparable gates. From the unused subword remove the first occurrence of each edge together with their entire unused down-set as the next block. This is an ideal. Repeat until impossible.

Failure by block $`k`$ has a witness with $`j\le k`$ upward empty intervals interleaved with backwards dependency chains. Set $`a_j=s+1`$ on a missing edge $`i_j`$ at first failure. For each chosen edge $`i_l`$ let $`b_{l-1}`$ be its last occurrence removed through block $`l-1`$, or zero if none. Then $`(b_{l-1},a_l)`$ contains no $`i_l`$. For $`l>1`$ the gate at $`b_{l-1}`$ was in block $`l-1`$, since each successful block contains every edge. It is below some selected first unused occurrence $`a_{l-1}`$ on an edge $`i_{l-1}`$ in that block. Recursion proves the description with $`b_0=0`$. The connecting chains lie in different blocks and therefore use disjoint occurrences. Empty intervals on any one edge are disjoint since removals on that edge are prefixes.

Bucket times by $`\lfloor t/N\rfloor`$. Let upward bucket differences be $`u_l`$ and downward ones $`v_l`$ (from $`a_l`$ down to $`b_l`$ for $`l<j`$), all nonnegative. Then $`U=\sum u_l`$ satisfies $`\sum v_l=U-\lfloor(s+1)/N\rfloor`$. All bucket endpoints are determined. At least $`U-j`$ full buckets counted with their corresponding forbidden edge are inside the empty intervals. These edge-bucket pairs are distinct. The probability of their absences is at most $`e^{-U+j}`$ by independence of slots and $`1-x\le e^{-x}`$.

A chain traversing $`p=|i_{l+1}-i_l|`$ edge steps must include an ordered occurrence of the $`p`$ labels along the path after leaving its starting label and including the destination, within $`N(v_l+1)`$ slots. For long jumps $`p>4e(v_l+1)`$ select such occurrences. The selected time slots across all long jumps are distinct. Fixing them costs $`N^{-p}`$ per jump. Removing them from the absence estimate loses at most a factor $`e^p`$ per jump since at most $`N`$ labels are forbidden per slot. Thus after summing over slots the extra factor is bounded by

```math
\binom{N(v_l+1)}p(e/N)^p\le(e^2(v_l+1)/p)^p.
```

For short jumps impose no chain test. Summing over signed displacements therefore costs at most $`C_3(1+v_l)`$ per jump by the geometric tail with ratio $`e/4<1`$. Only the actual witnesses must use disjoint slots. Their number of slot choices is upper bounded by the unrestricted product of binomial coefficients.

There are $`N`$ possible initial edges. For fixed $`U`$ the two lists of differences can be chosen in at most $`\binom{U+j}j^2`$ ways by weak compositions. Also $`\prod(1+v_l)\le(1+U/j)^j`$ by padding with zero. Thus the failure probability is bounded by

```math
\sum_{j=1}^k\sum_{U\ge\lfloor(s+1)/N\rfloor}N e^{-U}[C_4(1+U/j)^3]^j.
```

Choose $`\delta>0`$ with $`(1-\delta)A>1`$. For $`k=\lfloor c_A\log n\rfloor`$ with $`c_A`$ sufficiently small, the bracket to power $`j`$ is at most $`e^{\delta U}`$ uniformly, since $`x\log(C_4(1+1/x)^3)\to0`$ at zero. The sum tends to zero. At the design time take $`1<A<1/\gamma`$ and append remaining gates to the final block.

## An upper bound invariant under equivalent Haar schedules

In the two-copy Heisenberg action write swap strings in the tensor basis of local identities and swaps. These are linearly independent. Equal pairs are fixed. An unequal pair becomes the sum of the two equal pairs with coefficient $`q/(q^2+1)=b/2`$ each by Haar twirling and taking two traces. Start at a prefix swap of length one. The sum of coefficients on nonconstant strings never increases. Every spanning connected block multiplies this sum by at most $`b`$: each nonconstant branch must meet an unequal pair somewhere in the block, and constants never feed back. With $`L`$ blocks the remaining sum is at most $`b^L`$.

In the original word follow one positive branch toggling the prefix between lengths one and two whenever an unequal pair is hit. This works for $`n\ge3`$ and uses only the first two edges. If their total appearances are $`H`$, the remaining sum is at least $`(b/2)^H`$. That sum depends only on the unitary law, including for reordered or lengthened schedules. Hence $`L\le H\log(2/b)/\log(1/b)`$. Its expectation is $`O(s/N)`$, completing the order-two assertion.

## Context and sources

Conjecture 4 and Appendix B of arXiv:2510.23726 motivate the optimized count. The cumulative parity and Glauber representation appears in Appendix C.3 of arXiv:2612.34759 for brickwork. Here I treat uniform independent path-edge draws, control sites missed by the word in CP order and give a scheduling proof and a law-invariant upper bound. I also consulted the related two-dimensional brickwork work.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12873) · [arXiv 2510.23726](https://arxiv.org/abs/2510.23726) · [arXiv 2612.34759](https://arxiv.org/abs/2612.34759) · [arXiv 2612.39505](https://arxiv.org/abs/2612.39505)
