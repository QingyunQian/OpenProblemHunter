# A dimension-uniform gap for one-qubit projective simulation and a limsup below 0.870115

The explicit upper-bound alternative on the card, including whether a uniform gap exists. The exact infimum at each dimension and the exact limiting values remain open.

For every $`d=3q+r\ge3`$, $`0\le r<3`$, I obtain $`c_2(d)\le 1-(3q-r)/(64(d-1))\le255/256`$. Moreover $`\limsup_{d\to\infty}c_2(d)\le m^2<0.870115`$, where $`m`$ is the mean square root under the aspect-one-half Marchenko–Pastur law. The upper bounds apply even when each random branch may use an arbitrary POVM with at most $`2d`$ nonzero effects.

## 1. A witness allowing arbitrary branching

Use the score $`S(F)=\sum_i\langle g_i,F_i g_i\rangle`$. A projective measurement in dimension $`2d`$ has at most $`2d`$ nonzero projectors, so its compression has at most that many active labels. Classical postprocessing may be decomposed into random deterministic maps. A uniform score bound for a single branch thus holds on the full convex set.

On a block of dimension $`h`$, even if $`\sum F_i\le I`$, form $`v_i=F_i g_i/\sqrt{\langle g_i,F_i g_i\rangle}`$ with zero vector for zero score. Then $`v_i v_i^*\le F_i`$ by Cauchy–Schwarz, so the matrix of columns $`v_i`$ is a contraction. By Euclidean duality applied to the individual square roots and then trace norm duality, for a nonempty active set $`J`$,

```math
\sqrt{S(F)}
 \le \max_{\substack{p_i\ge0,\ \sum p_i=1\\ \mathrm{supp}(p)\subseteq J}}
 \left\|[\,\sqrt{p_i}g_i\,]_i\right\|_*
 =\max_p \operatorname{Tr}\sqrt{\sum_i p_i g_i g_i^*}.
```

Here the star norm is the sum of singular values.

## 2. Finite construction

On each of $`q`$ disjoint triples use the nine vectors given by the cyclic shifts of $`(0,1,-\omega^j)/\sqrt2`$, $`j=0,1,2`$, with $`\omega=e^{2\pi i/3}`$. Their projectors sum to $`3I`$ and all distinct squared overlaps equal $`1/4`$. Use one third of each projector as the measurement effect. On the remaining $`r`$ dimensions use the coordinate projectors. All labels are distinct. Take the test vectors to be the corresponding unit vectors.

In a triple with $`k\ge1`$ active labels, compress these effects onto the triple. The matrix $`B=\sum p_i g_i g_i^*`$ has trace one and purity $`(1+3\sum p_i^2)/4\ge(1+3/k)/4`$. With eigenvalues $`\lambda_i`$,

```math
3-(\operatorname{Tr}\sqrt B)^2
 =\sum_{i<j}(\sqrt{\lambda_i}-\sqrt{\lambda_j})^2
 \ge \tfrac12\sum_{i<j}(\lambda_i-\lambda_j)^2
 \ge (9-k)/(8k).
```

The first bound uses $`(\sqrt{\lambda_i}+\sqrt{\lambda_j})^2\le2`$. Thus a missing label costs at least $`1/64`$ whenever $`k\le8`$. This holds also for an empty triple and for each missing singleton. The branch misses at least $`9q+r-2d=3q-r`$ labels. Its score is at most $`d-(3q-r)/64`$, whereas depolarization of the target gives exactly $`td+1-t`$. This proves the asserted bound, using $`4(3q-r)\ge d-1`$.

## 3. A uniform random-frame estimate

Let $`n=d^3`$, and take independent standard complex Gaussian columns $`g_i`$ scaled to covariance $`I/d`$. Set

```math
Z(p)=d^{-1/2}\|[\,\sqrt{p_i}g_i\,]_i\|_* ,
 \qquad m_d=\mathbb E Z((1/(2d))_{i=1}^{2d}).
```

Pad weights by zeros. I claim that with probability tending to one

```math
\sup_{|\mathrm{supp}(p)|\le2d} Z(p)\le m_d+o(1).
```


First, for each fixed support, $`\mathbb E Z`$ is concave in the weights by trace square-root concavity (also from the infimum of $`\operatorname{Tr}(BX^{-1}+X)/2`$ over $`X>0`$ for $`\operatorname{Tr}\sqrt B`$). By symmetry and padding, the expectation for any fixed subprobability vector on at most $`2d`$ entries is at most $`m_d`$.

With probability tending to one all $`\|g_i\|=1+o(1)`$ uniformly. Indeed $`d\|g_i\|^2`$ is a sum of $`d`$ unit exponentials and the moment generating function gives tails bounded by $`2\exp(-d\epsilon^2/4)`$ for relative errors $`0<\epsilon<1`$. Discard weights greater than $`d^{-1/2}`$. There are at most $`\sqrt d`$ of them and by the triangle inequality on columns their contribution to $`Z`$ is at most $`2d^{-1/4}`$ on this event.

For fixed remaining weights the Lipschitz constant in the underlying independent standard real Gaussians is at most $`\sqrt{\max p_i/(2d)}\le d^{-3/4}/\sqrt2`$. This follows from the nuclear to Frobenius bound with factor $`\sqrt d`$. A Lipschitz function of constant $`L`$ has upper deviation probability at most $`\exp(-2t^2/(\pi^2L^2))`$. For completeness, use independent standard real Gaussian vectors $`X,Y`$. Jensen bounds the centered exponential moment by that of $`f(X)-f(Y)`$. Integrate the derivative along $`X\sin s+Y\cos s`$ for $`0\le s\le\pi/2`$ and apply Jensen again to the uniform average. The velocity is an independent standard Gaussian at each fixed $`s`$, giving moment bound $`\exp(\pi^2\theta^2 L^2/8)`$ at parameter $`\theta`$. Smooth approximation and exponential Markov give the claim.

Round each remaining square-root weight down to a multiple of $`d^{-2}`$. The error in $`Z`$ is at most $`2\sqrt{2d}\,d^{-2}`$ by the Frobenius bound. There are at most $`\exp(O(d\log d))`$ grids including the choice of supports. Take $`t=d^{-1/8}`$, so the deviation exponent is of order $`d^{5/4}`$. The union bound proves the claim. In particular, neither the support nor the probabilities have to be independent of the frame.

## 4. Turning the frame into a POVM

Let $`B=(d/n)\sum g_i g_i^*`$. Independence gives $`\mathbb E\|B-I\|_F^2=d^2/n`$, so on events of probability tending to one $`B=I+o(1)`$ in operator norm. Take $`M_i=(d/n)B^{-1/2}g_i g_i^* B^{-1/2}`$. They sum to identity and

```math
S(M)=(d/n)\sum_i|\langle g_i,B^{-1/2}g_i\rangle|^2=d(1+o(1)).
```

The noise part is nonnegative. Therefore simulation implies $`t S(M)\le d(m_d+o(1))^2`$ by Sections 1 and 3. This gives deterministic existence in each sufficiently large dimension.

For a $`d`$ by $`2d`$ standard complex Gaussian matrix $`X`$, $`m_d=\mathbb E\,d^{-1}\operatorname{Tr}\sqrt{XX^*/(2d)}`$. By the Marchenko–Pastur theorem (see also Montanaro, Theorem 4.1), this converges to the integral of $`\sqrt x`$ against density $`\sqrt{(b-x)(x-a)}/(2\pi c x)`$ on $`[a,b]`$, with $`c=1/2`$ and $`a,b=(1\mp\sqrt c)^2`$. Truncation above $`R`$ costs at most $`1/\sqrt R`$ in expectation by the first moment. Substitution gives

```math
m=\frac2\pi\int_0^\pi\frac{\sin^2\theta}{\sqrt{1+c-2\sqrt c\cos\theta}}\,d\theta
 =1+\sum_{k\ge1}c^k(u_k^2-u_{k-1}u_{k+1}),\qquad
 u_k=4^{-k}\binom{2k}k .
```

Indeed expand the two conjugate inverse square roots by absolutely convergent binomial series and take the constant term against $`1-\cos 2\theta`$. Every correction is negative since $`u_{k+1}/u_k`$ increases. The first twelve corrections already prove $`m^2<0.870115`$. The same proof works for a fixed ancillary dimension $`b_0\ge2`$ by using support size $`b_0d`$ and aspect ratio $`1/b_0`$.

## Context and sources

Brinster et al. give numerical upper bounds in small dimensions and pose the dimensional question. Singal, Maciejewski and Oszmaniec study single-qubit implementation with postselection. Kotowski and Oszmaniec give a dimension-independent simulation result. Montanaro relates random-state discrimination to the Marchenko–Pastur law. The additional step here is uniformity over all subsets and over all nonuniform weights chosen after seeing an oversampled frame. I found no earlier submission on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10978) · [arXiv 2511.04446](https://arxiv.org/abs/2511.04446) · [Source 2](https://www.nature.com/articles/s41534-022-00589-1) · [arXiv quant-ph/0607011](https://arxiv.org/abs/quant-ph/0607011) · [arXiv 2501.09339](https://arxiv.org/abs/2501.09339)
