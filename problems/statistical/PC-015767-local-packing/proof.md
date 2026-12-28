# Half-optimal local distance packing at every fixed exclusion radius (PC-015767)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result

Fix $k\ge2$. Put $G\sim G(n,d/(n-1))$, $D=d^k$, and $\Phi=n\log D/D$, with natural logarithms. For $0<\epsilon<1/2$ and sufficiently large fixed $d$, as $n\to\infty$,

* a finite-radius rule with iid continuous marks produces a distance-$k$ packing of size at least $(1-\epsilon)\Phi$ with high probability,
* no finite-radius rule produces a feasible packing of size at least $(1+\epsilon)\Phi$ with probability bounded away from zero.

The radius can depend arbitrarily on $d,k,\epsilon$. Each decision may use the labelled induced ball in the original graph, the marks and global parameters. The upper bound even permits shared random bits independent of the graph and radii $o(\log n/\log\log n)$. The optimum is $(2+o_d(1))\Phi$ by Atkinson and Frieze (their $d/n$ convention transfers by monotone sandwich). This gives a sharp factor-two gap for local algorithms. A low-degree obstruction under a stronger success criterion is proved below. Unrestricted polynomial time and the full growing-degree window remain open.

## Priority greedy

Give the Poisson($d$) Galton–Watson tree $T$ independent uniform $[0,1]$ clocks. Accept each vertex on arrival if no previous acceptance lies within tree distance $k$. This is well defined. In a time interval of length $h$ sufficiently small there is a.s. no infinite simple path in $T^k$ with all marks in that interval. A length-$m$ path starting at depth at most $r$ sits inside a subtree containing the root, of at most $km+r$ edges and at least $m+1$ marked vertices in the interval. Each ordered rooted shape with $s$ edges has expected number of embeddings at most $d^s$ by Poisson factorial moments. The expected count of eligible marked shapes with embeddings is at most
$$
\sum_{s=m}^{km+r}(4d)^s 2^{s+1}h^{m+1}=o(1)
$$
for fixed $r$, since there are at most $4^s$ shapes. Partition the clock interval into finitely many such bins. Any infinite decreasing path would eventually stay in one. Local finiteness then implies every decision has a finite decreasing dependency tree.

Let $u(t)$ be the root acceptance probability by $t$, and $q(t)$ the probability of some acceptance in generations 0 through $k-1$ by $t$. Then
$$
u'(t)=\exp(-d q(t))\qquad\text{a.e.}
$$
Indeed, condition on the root clock being $t$ and run its child branches separately up to this time. All conflicts across branches have both endpoints at root depth at most $k-1$. Until the first acceptance at depth at most $k$, the separate and coupled processes agree, including on that first acceptance. Any discrepancy before it would trace back along a finite decreasing path to an earlier accepted cross-branch blocker in the ball. Thus root acceptance requires and suffices that each independent branch be empty through its own generation $k-1$. Poisson averaging gives the identity.

Let $B$ be the root ball of radius $k-1$. Root exchange gives
$$
q(t)\le \mathbb E\sum_{v\in B}1_{\{v\text{ accepted by }t\}}
=\mathbb E[|B|1_{\{\text{root accepted by }t\}}].
$$
Indeed summing over a distinguished descendant at depth $j$ gives measure $d^j$ times a path of length $j$ with independent ordinary Poisson offspring and their trees attached at every vertex by Poisson size bias. Reversing the path preserves the marked law.

Except with probability $O_k(e^{-c\sqrt d})$ every vertex through generation $k-2$ has at most $d+d^{3/4}$ children, by a Poisson tail and union bound in expectation. Also $\mathbb E |B|^2=O_k(d^{2k-2})$ by conditioning one generation at a time. Cauchy–Schwarz gives uniformly
$$
d q(t)\le A u(t)+b,\qquad A=(1+O_k(d^{-1/4}))D,\qquad b=o_d(1).
$$
Integrating $(e^{Au})'\ge A e^{-b}$ yields $u(1)\ge \log(1+A e^{-b})/A=(1-o_d(1))\log D/D$.

On a finite graph accept only if there is no decreasing path of length $m$ from the vertex in $G^k$ and the resulting recursion accepts. This is a subset of greedy of radius $km$ in $G$. At fixed $d$ choose $m$ large to lose less than $\epsilon\log D/(3D)$ on the tree. The finite-radius mean converges to the tree mean by breadth-first exploration (binomial offspring converge to independent Poisson variables, collisions vanish at fixed depth after truncating the explored size). Two uniformly chosen balls converge to independent copies by the same exploration. Thus the variance of the selected fraction vanishes.

## A path estimate for correlated graph powers

Starting at stationarity resample the $M=\binom n2$ edge bits one at a time in cyclic order. Prescribe packings $S_i$ at chosen times with union $U$ of size at most $C\Phi$, $C$ fixed. Write $F=\bigcup_i\binom{S_i}{2}$. Assign each pair to just one time when it is constrained. Consider all simple $k$-edge paths joining that pair with internal vertices outside $U$ at the assigned time. Each witness is a conjunction of independent Bernoulli coordinates (one per edge and refresh version). Their mean count is
$$
\mu=|F|(n-|U|)_{k-1}p^k=(1+o_d(1)+o_n(1))|F|D/n,\qquad p=d/(n-1),
$$
with falling factorial notation.

For a fixed witness a different witness sharing $j$ bit coordinates has $1\le j<k$ if dependent, since the same full path is counted only once. The shared segments fix at least $j$ internal vertices. Each $s$-edge segment fixes $s+1$ vertices with at most one endpoint of the second path. If no endpoint is fixed, there is an additional fixed internal vertex. Thus the number of such witnesses is
$$
O_k\left(|U| n^{k-1-j} + |U|^2 n^{k-2-j}\right)
$$
where impossible terms count zero. Positions and orientations cost only a constant. Conditional on the first witness the second costs $p^{k-j}$. Summing gives $O_{k,C}(\log D/d)$ uniformly in the chosen times. Janson's inequality gives
$$
\Pr(\text{all prescribed packings feasible})
\le\exp[-(1-o_d(1)-o_n(1))|F|D/n]. \tag{1}
$$
This estimate handles the dependence between conflicts in graph powers.

## Entropy and interpolation

Set $L=2+\lceil 4/\epsilon^2\rceil$ and $\Psi=\Phi\log D$. On the first $(L-1)M$ updates including time zero the following hold with failure probability $\exp(-\Omega_{d,k,\epsilon}(n))$. Errors in coefficients below vanish as $n\to\infty$ followed by $d\to\infty$.

1. Every packing has size at most $3\Phi$ by (1) and the first moment at size $\lceil3\Phi\rceil$, with log bound $(3-9/2+o(1))\Psi$.
2. No sequence of $L$ packings at any times, of sizes $a_i\Phi$ with $1+\epsilon\le a_i\le3$, adds $b_i\Phi$ previously unused vertices at each $i\ge2$ with $\epsilon/2\le b_i\le\epsilon$. Indeed, at fixed sizes and increments the log number is at most $(a_1+\sum_{i\ge2}b_i+o(1))\Psi$ by choosing fresh entries from $[n]$ and old ones from at most $3L\Phi$ vertices. But $|F|/\Phi^2\ge a_1^2/2+\sum_{i\ge2} b_i(a_i-b_i/2)-o_n(1)$ by counting pairs involving each increment. The net coefficient after (1) is at most $1/2-(L-1)3\epsilon^2/8+o(1)<0$. Sizes, increments and times cost only polynomial factors.
3. For a fixed algorithm with seed fixed, take any union of up to $L$ previous outputs of size at most $3\Phi$ each, up to time $t$. At $t+M$ within the path, no packing intersects that union in $\Phi/2$ or more vertices. Conditional on the history the new graph is independent. Apply (1) to subsets of size $\lceil\Phi/2\rceil$ of the union, with log counting cost $O_L(\Phi)$ against a penalty $(1/8+o(1))\Psi$, then union bound over the polynomially many choices of output times.

Thus if outputs are always feasible and reach $(1+\epsilon)\Phi$, some step adds more than $\epsilon\Phi/2$ vertices relative to the previous step. Otherwise start with the initial output and repeatedly stop on first adding at least $\epsilon\Phi/2$ outside the union so far. Each stop occurs within $M$ updates by item 3 and adds at most $\epsilon\Phi$, contradicting item 2.

For the local rule delete every selected vertex in conflict, increasing the radius by $k$ and preserving successes. If success has probability bounded below on a subsequence, fix a seed for each $n$ so this remains true over graphs. Apply the obstruction with $\epsilon/2$ in place of $\epsilon$. On graphs of maximum degree at most $\log n$, changing one edge between two such graphs affects at most $n^{o(1)}$ decisions by locality. For concentration use $n$ independent input blocks, one per vertex containing its edges to larger labels. For good graphs differing in $h$ blocks the output sizes differ by at most $h n^{o(1)}$, as every changed ball lies near an endpoint of at most $2h\log n$ changed edges in one of the graphs. Extend the size function by taking the minimum over good graphs of their size function plus this Lipschitz constant times block distance. McDiarmid's inequality gives tails $\exp(-n^{1-o(1)})$ for deviations of order $\Phi$. The degree exception is $n^{-\omega(1)}$ by a binomial tail. Positive success probability forces the extended mean to be at least $(1+3\epsilon/4)\Phi$ eventually along that subsequence. Thus all polynomially many path times simultaneously reach $(1+\epsilon/2)\Phi$ with small jumps with high probability, a contradiction.

## Low-degree consequence

Let $f$ be a random polynomial vector of degree $s\ge1$ in the original edge indicators, $\mathbb E\|f\|^2\le\gamma\Phi$, $\gamma\ge1$. Threshold at 1. Allow up to $\epsilon\Phi/16$ entries in $(1/2,1)$ and a repair changing up to $\epsilon\Phi/16$ memberships of the threshold set. Demand feasibility and size $(1+\epsilon)\Phi$ after repair. There are constants $c_0,C_0>0$ depending on $d,k,\epsilon$ such that $\gamma s\le c_0 n/\log n$ and failure probability $\le n^{-C_0\gamma s}$ are incompatible.

Indeed fix a seed with both failure and norm bounds inflated at most threefold by Markov's inequality. Wein's Proposition 2.6 for this refresh path gives probability at least $p^{4(L-1)s/c}$ of no squared jump of $f$ exceeding $c\,\mathbb E\|f\|^2$ for $c=\epsilon/(96\gamma)$. On that event the squared jumps are at most $\epsilon\Phi/32$. Each step adds at most $(4/32+1/16+2/16)\epsilon\Phi<\epsilon\Phi/2$ vertices on simultaneous success, by charging old scores at most $1/2$ to the squared jump. The probability lower bound dominates both the exponential exceptional probabilities above and $3((L-1)M+1)n^{-C_0\gamma s}$ for small enough $c_0$ and large enough $C_0$. This contradicts the forced jump.
