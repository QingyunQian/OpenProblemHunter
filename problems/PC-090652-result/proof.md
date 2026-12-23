# The sharp leading upper bound on both canonical BKT response thresholds

The high-temperature side of the stated threshold problem, with the hard core, periodic twists and the joint canonical limit in the question.

Set $`D=|\log(na^2)|`$ and $`A=\log D`$. For all sufficiently dilute parameters both thresholds are at most $`4\pi n/(A-3\log A-6)`$. Above this bound the finite-volume helicity modulus vanishes exponentially in the side length up to polynomial factors. In particular the requested normalized limsup is at most one.

## 1. Canonical cycles

Write $`V=L^2`$, $`\beta=1/T`$, $`p=4\pi\beta N/V`$ and let $`Z_j`$ be the zero-twist canonical partition function at particle count $`j`$ in the same box, $`Z_0=1`$. We work at fixed $`n,a,\beta`$ as $`N/V\to n`$, with $`D,A`$ defined using $`n`$. We prove the assertion for all $`4\pi\beta n<A-3\log A-6`$. Eventually $`p\le A-3\log A-5`$. Constants denoted by $`C`$ are absolute unless otherwise specified.

Let $`h_t`$ be the free torus heat kernel from zero for generator $`\Delta`$, and $`Q_k=V h_{k\beta}(0)`$. A normalized free $`k`$-cycle is a Brownian bridge from a uniform point back to itself in time $`k\beta`$ on the torus. Cut it into $`k`$ strands of duration $`\beta`$. An allowed family has distance strictly greater than $`a`$ between distinct strands at every equal strand time. The killed heat kernel formula and bosonic permutation sum give

```math
Z_j=\sum_{\sum k m_k=j}\prod_k{(Q_k/k)^{m_k}\over m_k!}\,
 \mathbb P(\text{independent free cycles are allowed}).
```

Indeed Dirichlet killing on the open configuration space gives the no-exit indicator (equivalently use exhaustion by interior smooth domains), and concatenating paths along permutation cycles yields the factors shown. A twist weights the same integral by $`\exp(\pm i\theta W_1)`$ with $`W_1`$ the total first winding, by gauging off the constant connection on the cover. For each finite box Gaussian image sums have all winding moments, so differentiation and reflection give $`Y=T\mathbb E W_1^2`$ in the allowed ensemble.

Marking one particle in a cycle gives

```math
j Z_j=\sum_{k=1}^j Q_k Z_{j-k} P_{k,j-k},
```

where $`P_{k,r}`$ is the success probability of inserting an independent free cycle into the allowed $`r`$-ensemble, including self-avoidance. Terms with zero partition function can be read as zero. Positivity also follows inductively below. We use

```math
{V\over4\pi k\beta}\le Q_k\le C(V/(k\beta)+1),
```

by the image sum. In particular $`Q_k\le C V/(k\beta)`$ for $`k\le N`$ if $`p`$ is small, but we retain both terms in general.

## 2. Collision estimates

For $`\beta/a^2\ge e^{D/2}`$ the following bounds hold for a fixed finite insertion cutoff $`K`$ and all sufficiently large boxes (depending on $`K,\beta,a`$).

* A free $`k`$-cycle, $`k\le K`$, has self-collision probability at most $`C k\log(2k)/D`$.
* Two independent free cycles of lengths $`k,l`$ have cross-collision probability at most $`Ckl\beta/(VD)`$, including arbitrary $`l`$.

Here are details. The area swept out by a disk of radius $`a`$ around a planar relative Brownian motion (generator $`2\Delta`$) in time $`\beta/2`$ has expectation at most $`C\beta/D`$. Integrate over disk centers. Given a hit, expected occupation of the concentric disk of radius $`2a`$ during the next $`\beta/2`$ is at least $`c a^2\log(\beta/a^2)`$ by integrating the Gaussian lower bound from $`a^2`$ to $`\beta/2`$. Total occupation integrated over centers up to time $`\beta`$ is $`4\pi a^2\beta`$. This proves the estimate by the strong Markov property. At arbitrary temperatures the crude bound $`C(\beta+a^2)`$ follows from the Brownian maximal second moment. Projection to the torus can only decrease swept area.

Split the strand time into two halves. A half-strand in a uniform loop has path law dominated by a constant times free Brownian motion from uniform measure: the remaining closing kernel divided by $`h_{l\beta}(0)`$ is bounded by $`h_{(l-1/2)\beta}(0)/h_{l\beta}(0)\le C`$ by the image bounds. This gives the cross estimate by integrating the initial relative position. For two strands on one loop at cyclic distance $`1\le b\le k/2`$, their two simultaneous half-strands have free increment laws with initial positions $`dx\,dy/V`$ multiplied by two gap kernels divided by $`h_{k\beta}(0)`$. The lengths of the gaps are $`(b-1/2)\beta,(k-b-1/2)\beta`$. Their maximum kernel product divided by the denominator is at most $`C/(b\beta)`$ for $`L^2\ge K\beta`$. This works also at $`b=1,k=2`$. Integrate over the relative starting position and sum over distances and both halves. For $`k=1`$ there is no self-collision.

To apply the cross estimate to the interacting ensemble, delete a marked old cycle of length $`l`$ and drop all its restrictions against the remainder and itself. Its free measure then has prefactor $`(Q_l/l) Z_{r-l}/Z_r`$. Thus for $`r+k\le N`$

```math
1-P_{k,r}\le {C k\over D}
 \left(\log(2k)+\sum_{l=1}^r(1/l+\beta/V)Z_{r-l}/Z_r\right).
```

For $`k=1`$ at arbitrary temperatures we have instead the cross term alone with $`1/D`$ replaced by $`1+a^2/\beta`$.

## 3. A bootstrap with two length cutoffs

Assume first $`\beta/a^2\ge e^{D/2}`$. Set

```math
M=\lfloor D/A^3\rfloor,\quad K=\lceil10 M A\rceil,\quad z=e^{-1/M},\qquad c=(1-1/A)/p.
```

We claim simultaneously for every $`1\le j\le N`$

```math
Z_j\ge \sum_{b\le\min(j,K)} c_b Z_{j-b}/b,\quad c_b=c\ (b\le M),\quad c_b=1/(2p)\ (M<b\le K). \tag{1}
```

All length sums start at one. Since $`\sum_{b=1}^M z^b/b\ge\log M-1`$ by $`1-z^b\le b/M`$, the weights $`c z^b/b`$ up to $`M`$ have sum at least one for large $`D`$ by the bound on $`p`$.

Suppose (1) is known through $`r`$. It implies for every $`l\le r`$

```math
Z_{r-l}/Z_r\le \max(1,eM/c)\,z^l. \tag{2}
```

Indeed $`u_i=z^i Z_{r-l+i}/Z_{r-l}`$, $`u_0=1`$, satisfies the lower convolution inequality with weights $`c z^b/b`$ up to $`\min(i,M)`$. For $`1\le i\le M`$ the single $`b=i`$ term gives at least $`c z^i/i\ge c/(eM)`$. For $`i>M`$ induction preserves this lower floor (capped at one) because the weights sum to at least one.

Consequently the old-cycle sum in Section 2 is at most $`C A`$ uniformly in $`r`$ for large boxes. Through $`K`$ its harmonic part is at most $`2p`$ directly by (1), and $`\beta K/V\le1`$. Above $`K`$ bound the whole tail by $`C(1+MA) M e^{-K/M}`$ using (2) and $`\beta/V\le1`$. In particular the cross estimate does not lose a power of $`M`$ at short lengths.

Now at step $`j`$ every insertion with $`k\le\min(j,K)`$ sees an old ensemble of size $`r=j-k<j`$. Its failure probability is at most $`C k A/D`$. For $`k\le M`$ this is $`O(A^{-2})\le 1/A`$ for large $`A`$. For $`M<k\le K`$ it is $`O(A^{-1})\le1/2`$. Only the first range supplies the renewal weights, while both ranges control the harmonic sum. Hence the marked-cycle identity restricted to these lengths gives (1), using $`Q_k/j\ge 1/(kp)`$. The empty ensemble starts the induction.

## 4. Arbitrarily high temperatures and winding

When $`\beta/a^2<e^{D/2}`$ we have $`p=O(e^{-D/2})`$ eventually. Use just $`k=1`$ to prove $`Z_{j-1}/Z_j\le 2p`$ inductively. For the old ensemble $`Z_{r-l}/Z_r\le(2p)^l`$ by the earlier steps. Thus the arbitrary-temperature cross bound is at most $`C(1+a^2/\beta)p=o(1)`$ since $`Na^2/V\to e^{-D}`$. Success at least half proves the induction. This handles the entire unbounded temperature range, with no monotonicity assumption.

In either case $`Z_{N-k}/Z_N\le C_0 e^{-\gamma k}`$ with $`\gamma>0`$ independent of volume. Cauchy–Schwarz bounds squared total winding by $`N`$ times the sum of cycle winding squares. Mark and delete one cycle as before, retaining its free winding distribution:

```math
0\le Y\le T N C_0\sum_{k=1}^N {V e^{-\gamma k}\over4\pi\beta k^2}
 \sum_{w\in\mathbb Z^2} w_1^2 e^{-L^2|w|^2/(4k\beta)} .
```

For nonzero winding, half the combined exponent gives at least $`c_{\gamma,\beta}L`$ by AM–GM. The remaining winding sum is bounded uniformly since $`k\le N=O(V)`$ at fixed density, and the remaining length sum converges. This proves the asserted vanishing along all box sequences, hence the threshold bound and leading limsup.

## Context and sources

[Seiringer and Ueltschi](https://arxiv.org/abs/0904.0050) give the leading temperature scale via grand-canonical correlation decay. I use the [Pollock–Ceperley winding observable](https://doi.org/10.1103/PhysRevB.36.8343) directly. The main additional step is a canonical insertion induction with two different length cutoffs. It avoids both ensemble conversion at the twist-curvature scale and any assumed log-concavity of the canonical partition functions.

[Proposal #5018](https://github.com/OpenRSI-Foundation/physics-commons/issues/5018) · [arXiv 0904.0050](https://arxiv.org/abs/0904.0050) · [Source 2](https://doi.org/10.1103/PhysRevB.36.8343)
