# A polynomial sampler from connected log increments for nonunital noise in two dimensions

The entire strict reset regime in the problem, at any depth, with the usual polynomially computable local channel and gate descriptions.

A single output conditional can be evaluated to additive error $`u`$ in time polynomial in the circuit size and $`1/u`$. My sampler approximates log probability increments by enumerating connected sets of noise locations of size $`O(\log(n/\epsilon))`$. A subset inversion of univariate logarithms handles repeated vertices. The exponent does not grow with the depth or the area of a spatial sampling window.

## Conditional increments

Let $`V`$ be the noise locations in the spacetime circuit. Put $`E=N-R_\tau`$. At each location use $`R_\tau+z_v E`$. For any output partial assignment $`x`$ write $`F_x`$ for its probability divided by the independent probabilities under reset. It is multiaffine with $`F_x(0)=1`$. Use the noise graph of the question, with adjacency through one gate, including idle wires. Let $`\Delta`$ bound its degree. Use a positive degree bound, as for the lattice geometry. A circuit with only isolated locations can instead be sampled directly.

Fix an output order, a prefix $`x`$, and an extension $`xb`$ on one more bit. Let $`v`$ be the final noise on this bit. For common scalar $`z`$ define

```math
h_b(z)=\log F_{xb}(z\mathbf 1)-\log F_x(z\mathbf 1)
```

using the series at zero. At $`z_v=0`$ the two normalized marginals agree as polynomials in all other variables. Thus only terms containing $`v`$ survive. Only connected supports occur because cutting the circuit at resets factors the restricted marginals over connected components (Pu et al., Lemma 2 of the supplement).

For clarity here are the precise inputs from their Proposition 2 and the count used for (S15). With $`A=2e(\Delta+1)`$, $`B=1+e(\Delta-1)`$, $`c=\|E\|_\diamond/(2a_\tau)`$, each degree-$`j`$ multivariate log coefficient is bounded by $`A^{j+1}c^j`$. At most $`e\Delta B^{j-1}`$ connected multisets of order $`j`$ contain a specified vertex. Consequently

```math
|[z^j]h_b|\le K\theta^j,\qquad K=2Ae\Delta/B,\qquad \theta=ABc<1 .
```

These are bounds on coefficients after division by multiplicity factorials. They allow arbitrary prefixes, even exponentially unlikely ones. The individual logs also converge in a disk larger than the closed unit disk by summing over all possible anchors for the fixed finite circuit. Exponentiating agrees with the corresponding polynomial near zero and hence throughout that disk. In particular at real $`z=1`$ all the marginals are positive and the real logs are legitimate.

Take $`0<\epsilon<1`$ and $`u=\epsilon/(8n)`$. Choose $`m`$ with $`K\theta^{m+1}/(1-\theta)\le u`$. A fixed upper bound strictly between $`\theta`$ and one suffices. The all-reset case is immediate. Compute the degree-$`m`$ truncation of $`h_0(1)`$ within $`u`$. Multiply its exponential by $`\langle0|\tau|0\rangle`$, round to within $`u`$ on a dyadic grid, and clip to $`[0,1]`$. The true conditional is at most one, so the probability error is at most $`e^{2u}-1+u\le4u`$. A fresh dyadic Bernoulli draw then gives the next bit. Coupling until the first differing bit bounds total variation by $`4nu<\epsilon`$.

## Computing the series in singly exponential order cost

The following step avoids enumerating partitions of labeled copies of insertion sites. For either assignment $`y`$ define

```math
f_T(z)=F_y(z\mathbf1_T),\quad
D_y(S)=\sum_{T\subseteq S}(-1)^{|S|-|T|}[\log f_T(z)]_{\le m}.
```

An individual monomial with support $`U`$ contributes to a restriction exactly when $`U\subseteq T`$. The alternating sum is therefore the sum of precisely the monomials of support $`S`$, **with all multiplicities included**. Its first possible degree is $`|S|`$. Sum $`D_{xb}(S)-D_x(S)`$ at one over all connected $`S\ni v`$, $`|S|\le m`$. This is the desired truncated increment with no multiplicity factors left over.

1. Enumerate rooted connected sets by all walks from $`v`$ of length at most $`2m-2`$, keeping distinct visited sets of size at most $`m`$. A depth-first traversal of a spanning tree visits every required set. The list has size $`\exp(O_\Delta(m))`$.
2. For each restriction compute $`f_T(z)=\sum_{U\subseteq T}w(U)z^{|U|}`$ by inserting $`E`$ exactly at $`U`$, with reset everywhere else. A reset is a trace and a fresh state. Only gates incident to these active wires need be kept. A nonincident gate has only traced outputs and contributes one after product boundary factors are removed. A measured reset output cancels its denominator. Thus each term uses $`O(|U|)`$ constant-size tensors, including the boundary state and effect tensors. Direct index enumeration costs $`\exp(O(|U|))`$ even if the total light cone is huge. The empty term is one.
3. If $`f_T=\sum a_j z^j`$ and $`\log f_T=\sum l_j z^j`$, set $`a_0=1`$ and use $`l_j=a_j-j^{-1}\sum_{i=1}^{j-1}i l_i a_{j-i}`$, with missing coefficients zero. This follows by differentiating. It costs $`O(m^2)`$ arithmetic operations per restriction. Enumerating $`U\subseteq T\subseteq S`$ costs only $`3^{|S|}`$ choices.

The result is $`\mathrm{poly}(n,T,m)\exp(O_\Delta(m))`$ work for the entire sample, with $`T`$ in this time bound denoting the circuit depth. For fixed channel and geometry this is polynomial in $`n,T,1/\epsilon`$.

## Arithmetic and uniformity

Approximate the local tensor entries, including the one-site reciprocal reset factors, by dyadics of a common precision $`b`$. Keep the normalized constant coefficient exactly one by definition. All retained tensor entries have absolute values bounded by a constant depending on $`a_\tau`$. The sum of absolute monomial magnitudes in any order-$`j`$ raw coefficient is at most $`\binom mj C^j`$ for a fixed $`C`$, using the active tensor count above. Each monomial has degree $`O(j)`$ in the local scalar entries. Expanding the formal logarithm by powers of $`f_T-1`$, a product contributing through order $`m`$ has total degree $`O(m)`$ and the sum of absolute coefficients with entries bounded by their enlarged constant bounds is at most $`\exp(O(m\log(m+2)))`$. Indeed there are at most $`2^m`$ ordered compositions of a given order and one may bound each binomial by $`m^j`$. The subset and walk sums add only singly exponential factors. Telescoping products therefore bounds the error by $`2^{-b}\exp(O(m\log(m+2)))`$. Choosing $`b=O(m\log(m+2)+\log(1/u))`$ with sufficiently large constants suffices. Exact rational processing of the rounded tensors uses polynomial bit length since a common power-of-two denominator of exponent $`O(bm)`$ and an additional factor $`m!`$ suffice for the truncated logs. The true increment is bounded by $`K\theta/(1-\theta)`$, so evaluating the final exponential to the stated absolute accuracy is polynomial-time as well. No exponentially small prefix probability is used as a divisor.

## Finite test

The check uses a CNOT circuit with a biased reset mixed with a small identity component. For all one- and two-bit prefixes it compares the restricted series to the full multiaffine sum through degree six, including disconnected sets and contributions from repeated locations. This tests the inversion, while the proof above handles arbitrary quantum gates.

## Context and sources

I use Pu et al., arXiv 2612.01582, Supplement S1, for the reset expansion and coefficient estimates. Nelson et al., arXiv 2610.00548, give related statistical-mechanical sampling methods for depolarizing noise. The contribution is a direct support-by-support computation of conditional increments in the biased reset setting, including the complexity of finite precision.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14165) · [arXiv 2612.01582](https://arxiv.org/abs/2612.01582) · [arXiv 2610.00548](https://arxiv.org/abs/2610.00548)
