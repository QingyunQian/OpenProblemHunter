# Dense local Gibbs testing at high temperature

For [PC-90429](https://github.com/OpenRSI-Foundation/physics-commons/issues/3516) let $k\ge2$ be fixed, $m=\binom nk$, $`M=\sum_{j=1}^k3^j\binom nj`$. For large $n$ and $`0<\varepsilon\le c_k`$:

* For **all** $`\beta\ge C_k\varepsilon/\sqrt m`$, even collective measurements require $`\Omega_k(\sqrt m/\varepsilon^2)`$ copies.
* If $`\beta n^{k-1}\le c'_k`$, nonadaptive separate Pauli measurements use $`O_k(\sqrt M/\varepsilon^2)`$ copies.

Thus the minimax order is $n^{k/2}/\varepsilon^2$ throughout the overlap. For $k=2$ this includes constant small trace separations at $\beta=b/n$ for fixed sufficiently small $`b>0`$. For larger fixed $k$ the overlap requires shrinking accuracy. Compared with [Bluhm et al., Thm 17](https://arxiv.org/abs/2603.29809), the upper bound sharpens the rate under an extra temperature condition. We use normalized trace $\tau$ and corresponding Schatten norms unless explicitly discussing states.

## Lower bound via a conditioned dense commuting prior

Write $`\mathbb E_x`$ for uniform signs on the hypercube. Put

$$
U_a(x)=t\sum_{|S|=k}a_S x_S,\quad x_S=\prod_{i\in S}x_i,\quad f_a=e^{U_a}/\mathbb E_xe^{U_a},\quad t=A_k\varepsilon/\sqrt m.
$$

The alternative is diagonal with density $`f_a`$ relative to uniform, compared against uniform. It is in the class for $\beta\ge t$ and $`a\in[-1,1]^m`$. Draw coordinates independently uniform on that interval. Condition on

$$
G=\{\mathbb E_x e^{4U_a}\le4,\ \|a\|_2\ge\sqrt{m/6}\}.
$$

This has probability at least $1/2$ for large $m$ and small $`A_k\varepsilon`$, by Hoeffding's lemma giving expectation at most $e^{8mt^2}$ for the first statistic, Markov and the law of large numbers. Put $`b=\log\mathbb E_x e^{U_a}`$. The degree-$`k`$ polynomial $`W=U_a-b`$ has second norm at least $`A_k\varepsilon/\sqrt6`$. By hypercontractivity $`\|W\|_4\le3^{k/2}\|W\|_2`$, so Paley–Zygmund puts constant probability depending only on $k$ at $`|W|\ge\|W\|_2/2`$. Since $`|e^w-1|\ge(1-e^{-1})\min(1,|w|)`$, the trace norm is at least $\varepsilon$ by choosing $`A_k`$ large first and then $`c_k`$ small.

For fixed good $a$, the overlap $`F(z)=\mathbb E_x f_a f_z`$ has conditional mean one over good $z$. Flipping the signs of the coefficients according to any translation of the cube preserves the conditioning and acts transitively on inputs. On the convex set given by the box and the first condition alone,

$$
\partial_{z_S}F=t\mathbb E_x[(f_a-F) f_z x_S].
$$

By Parseval and Hölder, $`\|\nabla F\|_2\le C t \|f_a-1\|_4`$ since $`\|f_z\|_4\le4^{1/4}`$ by Jensen. We need an extra factor of $\varepsilon$. **Refine the conditioning** by also imposing $`\mathbb E_x e^{8U_a}\le 8`$ on both draws. The probability still exceeds $1/2$ for small $`A_k\varepsilon`$ by the same union bound, and both symmetry and the convex exponential constraints persist. Then $`\|f_a-1\|_4\le C\|U_a\|_8\|1+e^{U_a}\|_8\le C_k A_k\varepsilon`$ by hypercontractivity and normalization.

Extend from the convex set to all of Euclidean space with the same Lipschitz constant $`L=O_k(\varepsilon^2/\sqrt m)`$ by the McShane formula. The uniform box is the image of independent standard Gaussians under the coordinatewise Lipschitz map $2\Phi-1$. Gaussian concentration gives tails $2e^{-c u^2/L^2}$ around the unconditioned extension mean. Conditioning costs at most a factor two, and shifts the mean by $`O(L)`$ by integrating these tails. Hence conditionally $`\mathbb E |F-1|^j\le(C L\sqrt j)^j`$ for $j\ge2$. For $N L$ sufficiently small the series for $`\mathbb E e^{N(F-1)}`$ is at most $`1+C'(NL)^2`$ since its linear term vanishes.

The chi-square divergence of the $`N`$-copy mixture from uniform equals $`\mathbb E_{a,z} F(z)^N-1\le C'(NL)^2`$. Taking the constant small makes total variation less than $1/3$. Uniform comparator copies carry no information, and any measurement on diagonal states is a stochastic map of classical samples. This proves the lower bound.

## Upper bound

Use the degree bound $`\|B\|_s\le(s-1)^{k/2}\|B\|_2`$ for Hermitian Pauli polynomials and $s\ge2$ from [Montanaro–Osborne](https://arxiv.org/abs/0810.2435). For $D=-\beta H$ we have $`\|D\|_2\le C_k\beta n^{k/2}`$, $`\|D\|_\infty\le C_k\beta n^k`$. For integers $2\le j\le n$ these estimates imply $`\|D\|_j\le C_k c'_k j`$ using $k\ge2$, and for $`j>n`$ use the infinity norm. Thus $`\tau e^{2|D|}=O_k(1)`$ by the power series and $`j!\ge(j/e)^j`$. Along every segment between allowed exponents, $f=e^D/\tau e^D$ and $f^{-1}$ have bounded second norms.

The Hessian of $\log\tau e^D$ on traceless degree-$`k`$ directions $B$ is uniformly coercive. Indeed it is the quadratic form of the logarithmic mean of left and right multiplication by $f$ on $`C=B-\tau(fB)I`$, by differentiating the exponential integral formula. This mean dominates the harmonic mean entrywise in an eigenbasis. Weighted Cauchy–Schwarz therefore bounds the Hessian below by

$$
\frac{|\tau BC|^2}{\tau(f^{-1}B^2)}\ge c''_k\|B\|_2^2,
$$

using the fourth moment bound. For the difference $B$ of two exponents with Pauli coefficient vector $b$, the symmetrized relative entropy is $b\cdot\Delta$, with $\Delta$ the difference of vectors of Pauli expectations. Integrating the Hessian yields $`b\cdot\Delta\ge c''_k\|b\|_2^2`$. Pinsker in nats yields $`b\cdot\Delta\ge\|\rho-\sigma\|_1^2`$. Together they force $`\|\Delta\|_2\ge\sqrt{c''_k}\varepsilon`$ under the alternative.

Choose iid uniform axes per qubit, measure once and output $`Y_P=3^{|P|}`$ times the product of outcomes on the support if all axes match, zero otherwise. This is unbiased. Under the maximally mixed state, $`\mathbb E (v\cdot Y)^2\le3^k\|v\|^2`$ by orthogonality and the fourth norm is bounded by $`C_k\|v\|`$ by product hypercontractivity. For detail, on one uniform six-point space the map $a+g\mapsto a+\eta g$ for centered $g$ contracts $L^2$ to $L^4$ at $\eta=1/10$, by expanding the fourth power with $`\|g\|_\infty\le\sqrt6\|g\|_2`$ and $`2|a|\|g\|_2\le a^2+\|g\|_2^2`$. Tensorize by Minkowski and invert on degrees at most $k$. For general allowed states the outcome likelihood ratio has bounded second norm by diagonal pinching of $f$ in each chosen basis. Cauchy–Schwarz thus bounds the covariance operator by $`O_k(1)`$.

Take two independent batches, each with $s$ copies of each source. Dot the two sample mean differences. Its expectation is $`\|\Delta\|^2`$ and variance $`O_k(M/s^2+\|\Delta\|^2/s)`$ by independence and the covariance bound. Threshold at $`c''_k\varepsilon^2/2`$ and use Chebyshev with $`s=C_k\sqrt M/\varepsilon^2`$. This handles two unknown sources with single-copy measurements.

Run **python3 -IB check.py** for finite diagnostics of flip averaging, character orthogonality and measurement weights. The uniform bounds are analytic. General lower temperatures and endpoint separations remain open.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
