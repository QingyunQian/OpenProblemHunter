# PC-14431 · The localized contribution to repeated eigenvalues of a symmetric sign matrix

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14431) · Partial solution

Let $A$ be real symmetric with independent uniform signs on and above its diagonal. Fix an integer $j\ge2$ and a real constant $`C>2\ln2`$. Let $`L_j`$ be the event that a single eigenvalue admits a $`j`$-dimensional subspace of eigenvectors whose **joint support** (union of coordinate supports) has size at most $n-Cn/\ln n$.

## Result

There is $`\epsilon=\epsilon(C,j)>0`$ such that

$$
\Pr(L_2)=4^{-n}\left[36\binom n4+16\binom n3\right]+O(4^{-n}e^{-\epsilon n}). \tag{1}
$$

In particular the unrestricted probability $`s_n`$ is at least the displayed main term minus the error. Among localized doublets the leading contribution comes from two disjoint signed pairs with matching eigenvalues. A single signed triple gives the next term. Up to an exponentially smaller probability these are all possibilities, with common eigenvalue in $\{-2,0,2\}$.

We also obtain the corresponding formula at every fixed multiplicity. Let $`p(k,h)`$ count partitions of $k$ labeled elements into $h$ unlabeled parts of size at least two. Then

$$
\Pr(L_j)=2^{-jn}\sum_{h=1}^j\binom n{k}p(k,h)\,2^{j+jk+\binom h2-\binom{k+1}2}(2^h+2)+O(2^{-jn}e^{-\epsilon n}),\qquad k=j+h \text{ in each summand}. \tag{2}
$$

The open part of [Vu's Conjecture 8.4](https://arxiv.org/pdf/2005.02797) is now an upper bound on the case that every two-dimensional witness uses more than $n-Cn/\ln n$ coordinates. [Campos, Jenssen, Michelen and Sahasrabudhe, Theorem 1.2](https://arxiv.org/pdf/2203.06141v3) prove a global exponential upper bound. [Luh, O'Rourke and Shearer](https://arxiv.org/pdf/2612.20175v1) treat the distinct singular-value question. We use elementary arguments below and make no claim about the unrestricted sharp upper exponent.

## 1. Two elementary probability estimates

A uniform sign vector in dimension $k$ belongs to a fixed codimension-$`b`$ linear subspace with probability at most $2^{-b}$, by solving for $b$ pivot signs. If the upper bound is attained, each pivot is a signed copy of one of the free signs. Indeed its linear form takes values in $\{-1,1\}$ on the whole cube, so squaring and comparing multilinear coefficients shows that precisely one coefficient is nonzero and equal to a sign. Conversely this condition suffices.

We also need a vector bound. Let the columns $`v_i`$ of a real $`b`$-row matrix contain $q$ pairwise disjoint bases. Then

$$
\Pr\left(\sum_i \xi_i v_i=0\right)\le (K/\sqrt q)^b
$$

for independent signs and an absolute $K$. To see it, take the characteristic function averaged at $Tg$ for a standard normal vector $g$. As $T\to\infty$, this converges to the atom at zero by Gaussian integration. Bound the integrand by the product of absolute cosines on the selected bases. Hölder with exponent $q$ for each base gives the product of $q$ roots of expectations of products of $`|\cos|^q`$. For each base the $b$ phases become jointly uniform modulo $2\pi$ in the limit, since every nonzero Fourier coefficient decays by linear independence. Each such expectation therefore tends to $`(\int_0^{2\pi}|\cos t|^q\,dt/(2\pi))^b\le(K/\sqrt q)^b`$, using Gaussian decay about the maxima. This proves the bound. In particular if every nonzero row combination has support greater than $t$, greedy removal gives at least $\lfloor t/b\rfloor$ disjoint bases, since deletion of at most $t$ columns leaves full row rank.

## 2. Restricting the number of choices

Fix a prospective exact joint support $S$, $`|S|=k`$. Write $`B=A[S,S]`$ and expose $B$ first. A witness is contained in an eigenspace of $B$, and all $n-k$ independent outside rows on $S$ must annihilate it.

With probability $`1-\exp(-\omega(n))`$ **every** principal submatrix has all eigenvalue multiplicities below $d=\lceil n^{3/5}\rceil$. Indeed if $B-\lambda I$ has rank $a\le k-d$, a principal $`a`$-minor is invertible, as follows by symmetric diagonalization and selecting independent rows of the nonzero eigenvector matrix. Choose its indices and one additional index. Expose the principal block, all cross entries and that one additional diagonal entry. The characteristic polynomial of the enlarged principal block has at most $a+1$ possible roots for $\lambda$, since the shifted enlarged block must be singular. For each permissible root with invertible original minor, zero Schur complement fixes all remaining entries. The cost is at most $`2^{1-d(d+1)/2}`$ per choice, sufficient even after the union over supports, minors and roots. The empty minor is allowed.

We discard this exceptional event by a union bound. In subsequent conditional arguments impose only the multiplicity bound for the exposed $B$, so no conditioning on other blocks compromises independence.

For each of at most $k$ eigenvalues, choose at most $d$ outside rows whose restrictions to its eigenspace span all outside restrictions. There are $`\exp(o(n))`$ choices. Expose the chosen rows. Their common kernel in the eigenspace is determined. If they span, every remaining row must annihilate this entire kernel. For an upper bound choose a witness subspace of the desired type inside it whenever one exists, using only exposed data. Since we enumerate row indices and bound a necessary event, the remaining rows are still sampled independently. This device avoids a union over a continuum of witnesses.

## 3. All growing supports through the stated cutoff

Write $`N_0=n-k`$. Fix a large constant $`k_0>2j`$. For $`k_0\le k\le n/2`$, a $`j`$-space of exact support $S$ contains a vector with all $k$ coordinates nonzero, by avoiding finitely many proper hyperplanes. Apply the scalar estimate of §1 on each unexposed row, costing at most $`(K/\sqrt{k})^{N_0-d}`$. Choose $`k_0`$ sufficiently large that even after a factor $`2^n\exp(o(n))`$ the contribution is $`O(2^{-jn}e^{-\epsilon n})`$. For $`n/2<k\le n-n/\sqrt{\ln n}`$ the same bound beats every fixed exponential.

Now suppose $`Cn/\ln n\le N_0<n/\sqrt{\ln n}`$. The choice of $S$ costs $`\exp(o(n))`$. Put $`t=\lfloor n/(\ln n)^2\rfloor`$. For a witness $V$ let $h$ be the largest integer such that some $`h`$-subspace of $V$ has joint support size at most $ht$. We allow zero and have $`h<j`$ since $`k>jt`$.

* The internal block $B$ must already have an $`h`$-dimensional eigen-subspace supported on some $U$ with $`|U|\le ht`$. For $`h>0`$, all the rows from $S\setminus U$ to $U$ have rank at most $`|U|-h`$. Select at most $`|U|-h`$ of them spanning the row space. Every other row must lie in their span, costing at most $2^{-h}$ each. The support and row choices cost $`\exp(o(n))`$ and $`k=n-o(n)`$, giving $`2^{-hn+o(n)}`$. For $h=0$ use 1.
* Given $B$ and the chosen outside rows of §2, choose $V$ of this type in the determined kernel, and within $V$ take a complement to such an $`h`$-space. Every nonzero vector in that complement has support greater than $t$, or adjoining it contradicts maximality of $h$. Apply §1 in dimension $j-h$ to each remaining row. The extra factor is at most

$$
(K_j/\sqrt t)^{(j-h)(N_0-d)}\le \exp[-(j-h)(C/2-o(1))n].
$$

The first cost concerns only the internal block, and the second bound holds uniformly after its exposure. Since $`C/2>\ln 2`$, multiplying and summing gives an exponentially smaller order than $2^{-jn}$. This proves the required error bound for all these support sizes.

## 4. Bounded supports, classification and count

For $`k<k_0`$ use the spanning procedure with at most $k$ rows. If the determined kernel has dimension above $j$, each further row costs at most $2^{-j-1}$. If it has dimension $j$, its annihilator either attains the cube bound or misses by at least $2^{-k}$, by integrality of the count. Nonattaining cases thus contribute exponentially less than $2^{-jn}$ even including the polynomial number of choices.

In the attaining case the annihilator identifies signs within groups, by §1. No group is a singleton because the kernel uses every coordinate of $S$. There are $h=k-j$ groups, $1\le h\le j$. Up to diagonal sign switching, the witness consists of all vectors of sum zero separately within each group. The support, groups and relative signs are uniquely recoverable from this subspace (use proportional coordinate functionals on its annihilator within $`S`$). There are $`\binom nk p(k,h)2^j`$ such subspaces.

For a fixed one, diagonal switching preserves the sign law. In the switched coordinates each outside row must be constant within each group, probability $`2^{-j(n-k)}`$ in total. Internally each off-block rectangle is constant since it kills all coordinate differences and so does its transpose. Each diagonal block has the form $`\lambda I+b_i\mathbf1\mathbf1^\top`$ with $`b_i=\pm1`$ and the **same** $\lambda$ across groups. Thus $\lambda=0$ permits $2^h$ choices and $\lambda=\pm2$ one each. There are $2^{\binom h2}$ independent off-block signs out of $2^{\binom{k+1}2}$ internal arrays, giving the probability factor in (2).

Finally two distinct listed subspaces span dimension at least $j+1$. Regardless of whether the eigenvalues agree, each row outside their joint union must annihilate this span, costing at most $`2^{-(j+1)(n-4j)}`$ in total. Pairwise intersections therefore have exponentially negligible sum. The union gives (2) by Bonferroni. At $j=2$, $`p(3,1)=1`$ and $`p(4,2)=3`$, yielding (1).

## Small-order checks

Run `python3 check.py` with standard-library Python. Simultaneous row and column sign switches and global negation normalize the first row, with equal orbit sizes. The Gram matrix of the eigenvalue Vandermonde matrix has entries $`\mathrm{tr}(A^{i+j})`$ for $`0\le i,j<n`$ and is singular exactly at repeated eigenvalues. The code checks this with integer elimination, and counts the signed triple and disjoint-pair occurrences separately, including overlaps. The exact unrestricted probabilities for $n=3,4,5,6$ are $1/4,1/4,61/256,1847/8192$. The first moments in (1) are verified separately from the union probabilities. See [counts.txt](counts.txt).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
