# A logarithmic correction to Werner entanglement of purification at the Bell endpoint

One-copy von Neumann problem as $`f\uparrow1`$. The estimate is global over complex purifications of arbitrary finite dimension.

With $`p=(4f-1)/3`$ and $`h=1-p`$, the optimum in bits is $`H_2(1/(1+p))- (1+o(1))h^4/(32\ln(2)\ln(1/h))`$. The first term is the exact Schmidt-rank-two optimum near the endpoint. A third Schmidt amplitude is strictly beneficial and the leading correction is sharp.

## Conventions

Use natural-log entropy in the proof, dividing by $`\ln2`$ at the end. Write $`H`$ for binary entropy in nats. By a local unitary the state is $`p|\Phi^+\rangle\langle\Phi^+|+(1-p)I/4`$. Thus the marginals are maximally mixed and the correlation of any unit Pauli observable with its transpose is $`p`$. Set

```math
a=(1+p)/4,\quad b=(1-p)/4=h/4,\quad L=1/(1+p),\quad t=\ln(1/h).
```

We prove the expansion as $`h\downarrow0`$.

## Achievability and the extra Schmidt amplitude

Let $`s\ge0`$ be small, $`s=O(h^2)`$, and put

```math
w=s+b/(\sqrt a-s),\qquad M=\begin{pmatrix}\sqrt a&\sqrt b\\\sqrt b&w\end{pmatrix}.
```

Use the same local basis on both sides, initially the orthogonal states $`|0,u\rangle,|1,v\rangle`$, with $`u,v`$ orthonormal auxiliary vectors. Take the bipartite coefficient block $`M`$ on these two states, plus a separate coefficient $`\sqrt{a-w^2}`$ on $`|1,c\rangle\otimes|1,c\rangle`$, where $`c\perp v`$ is unit and

```math
|\langle u,c\rangle|^2=p/(2\sqrt a\sqrt{a-w^2})
```

with real positive overlap. Such a choice is possible since $`2a-p=h/2`$ and $`w^2=O(h^2)`$. The physical populations are $`a,b,b,a`$. The only surviving off-diagonal pair is 00 versus 11 with entry $`p/2`$, establishing the purification. The three Schmidt probabilities are

```math
\lambda(s)=\left(\sqrt a+\frac b{\sqrt a-s}\right)^2,\quad 1-\lambda(s)-s^2,\quad s^2,
```

since $`s`$ is one eigenvalue of $`M`$. We have $`\lambda(0)=L`$ and $`\lambda'(0)=(1+o(1))h/\sqrt2`$. At $`s=h^2/(8\sqrt2\,t)`$ the entropy is

```math
H(L)-\frac{h^2}{\sqrt2}(1+o(1))s+(4+o(1))t s^2
 =H(L)-(1+o(1))\frac{h^4}{32t}.
```

Indeed $`-H'(L)=-\ln p\sim h`$, the second derivative of $`\lambda`$ is $`O(h)`$ locally, and splitting off $`s^2`$ from a probability near one half costs $`s^2\ln(1/s^2)+O(s^2)`$.

## An axis chosen after the purification

Consider any purification with entropy at most $`H(L)`$, in Schmidt form $`\sum_i\sqrt{\lambda_i}|a_i b_i\rangle`$ with decreasing probabilities. Write $`\lambda=\lambda_0`$, $`\mu=\lambda_1`$, $`d=1-\lambda-\mu`$. Since Shannon entropy dominates minus log largest probability, $`\lambda>1/2`$, and grouping the tail gives $`\lambda\ge L`$. Also $`\lambda\to1/2`$ uniformly. Indeed projection on the physical Bell vector succeeds with probability $`f`$, and the normalized projection is a product of that Bell vector with an auxiliary vector, of largest Schmidt probability at most $`1/2`$. The trace distance of reduced states is at most $`\sqrt{1-f}`$. Necessarily $`d\to0`$: the entropy is at least $`H(\lambda)+(1-\lambda)\ln((1-\lambda)/\mu)`$ by the largest probability of the normalized remainder.

Choose a unit real three-vector defining a physical Pauli $`A`$ on the first side with $`\langle a_0|A|a_1\rangle=0`$. This is at most two homogeneous real constraints in three unknowns. Use $`B=A^t`$ on the second side and implicit identities on auxiliaries. Define $`x_i=\langle a_i|A|a_i\rangle`$, $`y_i=\langle b_i|B|b_i\rangle`$. Vanishing marginal means give $`x_0=-(\mu/\lambda)x_1+O(d)`$ and similarly for $`y`$. Expanding the correlation and using Cauchy–Schwarz gives

```math
p\le \frac{1-\lambda}{\lambda}x_1y_1+O(d)
 +2\sqrt d\sum_{i=0}^1\sqrt{\lambda_i}\sqrt{(1-x_i^2)(1-y_i^2)}. \tag{1}
```

In fact the top cross term vanishes, the tail-tail term is at most $`d`$, and the two diagonal terms give $`(\mu^2/\lambda+\mu)x_1y_1+O(d)`$. Each tail coefficient is at most $`\sqrt d`$, and the squared off-diagonal row norms are bounded by the displayed variances since both Pauli squares are identities. For $`d=0`$ the error is zero, so $`\lambda\le L`$. Together with the construction this solves the rank-two restriction near the endpoint.

## Matching the correction

Put $`s=\sqrt d`$. It suffices to consider $`s>0`$. Initially (1) implies $`\lambda-1/2=O(h+s)`$. Splitting the remainder into $`\mu,d`$ yields the uniform entropy bound

```math
S\ge H(\lambda)+s^2\ln(1/s^2)-O(s^2).
```

Since $`S\le H(L)`$ and the binary entropy loss from its maximum is quadratic, $`s^2\ln(1/s^2)\le C(h^2+s^2)`$, hence $`s=o(h)`$. Now (1) gives $`\lambda-L=O(s)=o(h)`$, and $`x_1 y_1\ge 1-O(s)`$ because $`(1-\lambda)/\lambda\le p`$. Thus $`|x_1|,|y_1|=1-o(h)`$ and $`|x_0|,|y_0|=1-h+o(h)`$. The term in (1) proportional to $`2s`$ is consequently at most $`(2\sqrt2+o(1))h s`$ including that factor. Using $`p-(1-\lambda)/\lambda=(\lambda-L)/(\lambda L)`$ yields

```math
\lambda-L\le(1/\sqrt2+o(1))hs .
```

The entropy comparison now gives

```math
H(L)-S\le (1/\sqrt2+o(1))h^2s-s^2(\ln(1/s^2)-O(1)).
```

Nonnegativity forces $`s=O(h^2/t)`$ since $`s=o(h)`$. Therefore the logarithm is at least $`(4-o(1))t`$. Maximization of the resulting quadratic gives the matching upper bound $`(1+o(1))h^4/(32t)`$ on the improvement. The estimates hold along every competitive sequence, without any dimension-dependent constants. Division by $`\ln2`$ gives the stated result. The difference from the rank-two analytic function is little-oh of $`h^4`$ but not big-oh of $`h^5`$, precluding a real analytic extension across this endpoint.

## Context and sources

Terhal et al. and Chen–Winter discuss the Werner optimization. The canonical interval of arXiv:2610.03630 is on the opposite side of the product point. Here a Pauli direction kills one transition between Schmidt vectors, making it possible to match a rank-three perturbation by a dimension-free lower bound. No earlier Commons solution was located.

[Proposal #5032](https://github.com/OpenRSI-Foundation/physics-commons/issues/5032) · [arXiv quant-ph/0202044](https://arxiv.org/abs/quant-ph/0202044) · [arXiv 1206.1307](https://arxiv.org/abs/1206.1307) · [arXiv 2610.03630](https://arxiv.org/abs/2610.03630)
