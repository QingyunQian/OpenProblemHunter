# Random restriction converts clique search into maximum-clique search

## Statement

Write $L=\log_2 n$, $k=(1+\eta)L+O(1)$ with $0<\eta<1$ fixed, and

$$
 \mu_j=\binom nj 2^{-\binom j2}.
$$

Suppose a polynomial-time algorithm on $G(n,1/2)$ returns a clique of size at least $k$ with probability $1-o(1)$. Allow randomness and arbitrary selection bias. Use fresh calls to this same algorithm with its usual coins. There is a randomized black-box algorithm finding a maximum clique with probability $1-o(1)$ in time

$$
 2^{(1-\eta^2)L^2/2+O(L\log L)} .
$$

Here the integer $k$ is the usual prescribed target size. Even if $\eta$ is only an existential real constant, using any smaller fixed rational in its place suffices to give the requested strict improvement. The argument works for any success probability bounded below by a positive constant.

## 1. Algorithm

Symmetrize the oracle by a fresh uniform permutation before each call. Check its answer and trim a successful answer to $k$ vertices in the permuted labeling before undoing the permutation. Call this procedure $A$ and its success probability on a fresh fair graph $\alpha$.

Set $p=2^{-\lceil 6\log_2\lceil L\rceil\rceil}$ for large $n$. In one trial on the given graph $G$,

1. Include vertices independently with probability $p$ in a set $B$. Form $H$ by copying $G[B]$ and drawing every other edge independently with probability $1/2$.
2. Run $A$ on $H$. If its answer is a $k$-set $C$ contained in $B$, form the union of $C$ and **all** its common neighbors in $G$. Keep the union only if it is a clique.

Return the largest verified clique found over $\lceil L^2\mu_k p^{-k}\rceil$ independent trials, with a singleton as fallback. The block is hidden from the oracle. For a random input each query has exactly the stipulated fair graph marginal. Queries need not be jointly independent over the random input. Conditional on $G$ the trials use independent randomness.

The time bound follows from $\log_2\mu_k=kL-\binom k2+O(L\log L)$ and polynomial work per trial. Standard exact permutation sampling uses expected polynomial time. For a strict time cap use rejection from uniform bit strings for each bounded integer with at most $n$ attempts, and skip the trial on failure. This skip probability is at most $n2^{-n}$, independent of the successful uniform draws, negligible even summed over all trials. The argument below uses the exact draws.

## 2. How much bias can survive restriction?

Fix a particular $k$-set $C$. For a fresh fair $H$, symmetry gives

$$
 \Pr(A(H)=C\mid H[C]\text{ complete})=\alpha/\mu_k=:q.
$$

Write $U$ for independent fair edge bits off the internal edges of $C$ and $P$ for their law conditioned additionally on $A(H)=C$. The density of $P$ relative to $U$ is the conditional output probability given the graph divided by $q$. In bits its relative entropy satisfies

$$
 D(P\|U)\le \log_2(1/q)=O(L^2).
$$

Take a random subset $S$ of these coordinates, independent of the bits, with each coordinate included with probability at most $p$. Coordinate selections may be dependent. Then

$$
 \mathbb E_S D(P_S\|U_S)\le p D(P\|U).
$$

Indeed for a fixed subset the chain rule expands the left divergence into $1-H_P(X_i\mid X_j,\ j<i,\ j\in S)$ for $i\in S$ in any fixed ordering. Each term increases weakly upon conditioning on all earlier bits. Average and use nonnegativity. By Pinsker's inequality and Jensen's inequality,

$$
 \mathbb E_S\|P_S-U_S\|_{\rm TV}
 \le \sqrt{(\ln 2)p\log_2(1/q)/2}=O(L^{-2}).
 \tag{1}
$$

Only the entropy of selection bias **after** fixing all edges of $C$ gets charged here.

## 3. A typical large clique is reachable

Fix any labeled $r$-set $K$ with $k\le r=O(L)$ and let $C$ be its first $k$ vertices in increasing order. For this section condition $G$ only on $K$ being complete. In a trial focus on the event $B\cap K=C$, of probability $p^k(1-p)^{r-k}$. This event is used only in the proof. The algorithm knows neither set in advance.

Conditional on the event, the additional edges copied from $G$ have index set

$$
 S=\binom B2\setminus\binom C2 .
$$

Every such edge touches the exterior of $K$, so its bit is free and fair under the conditioning on $G$. Each coordinate is selected with probability at most $p$. For a fixed $B$ the chance of returning $C$ on the query, averaged only over resampled edges and the oracle, is exactly

$$
 q\frac{P_S(G_S)}{U_S(G_S)} .
$$

This is Bayes' formula since the resampled bits have precisely the conditional uniform law given the copied bits and the complete $C$. Let $a(G)$ be this chance averaged over $B$ subject to $B\cap K=C$. Equation (1) implies

$$
 \mathbb E_{G\mid K\text{ complete}} |a(G)/q-1|
 \le 2\mathbb E_S\|P_S-U_S\|_{\rm TV}=O(L^{-2}).
$$

Thus except on a conditional $O(L^{-2})$ fraction of graphs, $a(G)\ge q/2$. Also, the probability of any common neighbor of $C$ outside $K$ is at most $n2^{-k}=O(n^{-\eta})$. Call a complete $K$ good if both the lower bound and the absence of such neighbors hold. We have proved uniformly

$$
 \Pr(K\text{ fails to be good}\mid K\text{ complete})=O(L^{-2}).
 \tag{2}
$$

For each fixed graph having a good $K$, one trial recovers $K$ itself with probability at least $p^k(1-p)^{r-k}q/2\ge p^k q/4$ for large $n$.

## 4. Transferring to an actual maximum

Let $s$ be the largest $j$ with $\mu_j\ge L$. Elementary binomial bounds give $s=(2+o(1))L$ by testing $(2\pm\epsilon)L$ for every fixed small $\epsilon>0$ and using the decreasing consecutive ratio $\mu_{j+1}/\mu_j=(n-j)2^{-j}/(j+1)$. In particular $\mu_{s+2}\le L n^{-1+o(1)}=o(1)$, so whp there is no $(s+2)$-clique.

For $r=s,s+1$, write $X_r$ for the number of $r$-cliques. Whenever $\mu_r\ge1$,

$$
 \operatorname{Var}(X_r)/\mu_r^2 \le 1/\mu_r+o(1).
 \tag{3}
$$

To see this, pairs meeting in at most one vertex have zero covariance. The diagonal gives at most $1/\mu_r$. For intersection $2\le i\le 2r/3$, the normalized contribution is at most $(r^2/n)^i 2^{\binom i2}$ by a union bound on fixed vertices of the first clique included in the second set. This sums to $o(1)$ since $r/3=(2/3+o(1))L$. For $i>2r/3$, $d=r-i\ge1$, the upper bound is

$$
 \mu_r^{-1}\binom rd\binom{n-r}d 2^{-rd+d(d+1)/2}
 \le \mu_r^{-1}(rn\,2^{-r+r/6+1/2})^d ,
$$

again summable to $o(1)$. This proves (3).

By (2), the expected number of bad complete $r$-sets is $O(\mu_r L^{-2})$. If $\mu_r\le L$, whp there are none. If $\mu_r>L$, whp $X_r\ge\mu_r/2$ by (3) and fewer than $\mu_r/2$ are bad by Markov's inequality. At $r=s$ there are whp cliques by (3) also in the equality case. Hence with probability tending to one there exists a **good maximum** clique, regardless of where the mean for the upper candidate size lies. This step avoids assuming the law conditioned on maximal size is the planted law.

For any graph with such a clique the failure probability over all trials is at most $\exp(-\alpha L^2/4)$. The returned largest verified answer is then maximum with high probability. This proves the theorem.
