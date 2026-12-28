# A local test for excluding depolarizing hashing witnesses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

All entropies here use natural logarithms. Ignore Pauli phases, take independent errors of law $P_p=(1-p,p/3,p/3,p/3)$ with total error probability $p$, and let $S$ have independent commuting check basis $g_1,\ldots,g_r$. For the syndrome $Y$ put
$$
 K(S)=H(E\mid E+S),\qquad D(S)=r\ln 2-H(Y),\qquad g(S)=K(S)-D(S).
$$
The coherent information of the normalized stabilizer projector is $n(\ln2-H(P_p))+g(S)$ by [#4330, §1](https://github.com/QingyunQian/OpenProblemHunter/blob/92b5e63c200d7548b704010964418ff5cb7bf5da/problems/PC-090483-ldpc-hashing-transition/proof.md).

Let $\lambda$ be the positive root of $\lambda^3+\lambda^2=1$ and set
$$
        p_b=3(1-\lambda)/4,\qquad \beta=\lambda^2.
$$
This is the single-direction crossing near $0.1838417503$ in [Khodaiemehr and Feng](https://arxiv.org/abs/2612.27233). With $a=1-p_b,\ b=p_b/3$, one has $a-b=\lambda$ and $2\sqrt{ab}+2b=\beta$, by substitution and the cubic.

## Deleting one check

Fix a basis element $g_i$ of weight $w$. Its neighbors are the other basis elements meeting its support. Suppose

* all neighbors have weight at least $w$,
* at **every site in the union of the supports of this check and its neighbors**, at most two basis elements act, and when two act their nonidentity Paulis are different.

There are no conditions further away. With $T$ the span of the other basis elements, for all $0\le p\le p_b$ we have
$$
                       g(S)\le g(T)-10^{-3}\beta^w.             \tag{1}
$$
In particular a smallest-rank positive witness has no such check in **any** basis. The test can be repeated on the remaining space, with basis changes allowed.

If the second condition holds everywhere, repeatedly delete a lightest remaining check without changing the other rows. This gives
$$
                D(S)-K(S)\ge 10^{-3}\sum_i\beta^{w_i}.          \tag{2}
$$
There is no bound on rank, weights, cycles or size of any pair intersection. The condition forces each nonempty intersection to have even size by commutation. For example take any finite simple graph and assign two fresh qubits to each edge. Its two endpoint generators act as X and Z respectively on both. Vertices of positive degree give independent generators, since their coefficients can be read independently at an incident edge. This includes connected graphs of unbounded rank with arbitrarily many cycles. In contrast, the [forest estimate of #11068](https://github.com/QingyunQian/OpenProblemHunter/blob/d9c5745d5790a6334bdbebbc8191a032f0b5eaa4/problems/quantum-information/PC-090483-overlapping-checks/forest.md) treats overlaps of one site with matching labels and weights at least four.

The boundary for **existence of a positive finite gain in this class** is sharp in the positive-hashing regime. A single check, which satisfies the hypotheses, suffices strictly above $p_b$ by [#4330](https://github.com/OpenRSI-Foundation/physics-commons/issues/4330). We do not establish the boundary for unrestricted stabilizers.

## Two increments in opposite orders

For independent fair bits $X_j$ let $O=E+\sum_j X_jg_j$. Given $O$, the error law is the product law conditioned on the indicated coset, and it determines $X$ bijectively. Thus $K(S)=H(X\mid O)$. Conditioning also on $X_i$ and subtracting its shift gives exactly $K(T)$ for the remaining uncertainty. Consequently
$$
  K(S)-K(T)=H(X_i\mid O),\qquad
  D(S)-D(T)=\ln2-H(Y_i\mid Y_{-i}).                           \tag{3}
$$
Increasing $p$ up to $p_b$ adds independent depolarizing noise to $O$ since the nontrivial Fourier bias $1-4p/3$ multiplies. This increases the first increment. The added syndrome vector is independent of the old one, so conditioning additionally on that vector shows that the second increment decreases. It suffices to work at $p_b$.

## Independent observations on the neighbors

Write $m_j$ for the overlap size with neighbor $j$ and $W_j$ for its weight. The overlaps on the center are disjoint, positive and even. After independently relabeling the Pauli plane at each site of the center, its observations consist of

* $w-\sum_j m_j$ letters shifted by $(X_i,0)$,
* for each $j$, a block of $m_j$ letters shifted by $(X_i,X_j)$.

The noise law is invariant under these relabelings. At any site of neighbor $j$ outside the center there is a binary linear functional taking its Pauli to 1 and the other Pauli, if present, to 0. Thus this site can supply an observation of $X_j$ through a binary symmetric channel of crossover $(1-\lambda)/2$.

Choose disjoint sets of such sites for the different neighbors. For a single neighbor we can use all $W_j-m_j$. In general we can use at least
$$
                        s_j=\lceil(W_j-m_j)/2\rceil
$$
per neighbor. Indeed two neighbors share no site in the center and share an even number elsewhere. Split the sites of each such pair equally between them and assign the sites used by only one neighbor to it. All selected noises are independent and no other unknown coefficient contributes to the chosen outputs. Discarding observations can only raise the first increment in (3).

For the second increment one may keep any subset of the neighboring syndrome bits and drop all other conditioning. In particular with
$$
   f(u)=\tfrac12[(1+u)\ln(1+u)+(1-u)\ln(1-u)]
$$
the increment is at least $f(\lambda^w)\ge\beta^w/2$. At small weights we also use one or two neighboring signs. The [finite verification](finite.md) proves (1) for $1\le w\le15$, and certifies the one-bit constant needed next.

## Arbitrarily large weights

Let $w\ge16$. Given an output of the retained experiment, denote its likelihoods by $L_{x,u}$ for center bit $x$ and vector of neighbor bits $u$. When the true values are $0,0$, the center posterior surprisal is
$$
 \ln\left(1+\frac{\sum_u L_{1,u}}{\sum_u L_{0,u}}\right)
 \le \sum_u\ln(1+L_{1,u}/L_{0,0}).
$$
By translation symmetry the expectation with true values zero equals the conditional entropy. The inequality follows by retaining the true term in the denominator and expanding a product. Each expectation on the right is the fair binary conditional entropy for a fixed shift. It uses $w$ depolarizing observations with nonzero shift, even where $u_j=1$, by independence of the two local axes. It also uses $s=\sum_{j:u_j=1}s_j$ shifted binary observations. Unshifted observations cancel.

Write $K_{16}$ for the fair binary conditional entropy using just 16 depolarizing observations. For $\kappa=\sqrt{1-\lambda^2}$ the entropy of each comparison above is bounded by
$$
                  \beta^w\kappa^s\,K_{16}/\beta^{16}.           \tag{4}
$$
Here is the walk calculation, extending the [one-bit formula](https://github.com/QingyunQian/OpenProblemHunter/blob/d9c5745d5790a6334bdbebbc8191a032f0b5eaa4/problems/quantum-information/PC-090483-overlapping-checks/forest.md) to mixed observations. Weight each output by the geometric mean of the two likelihoods. This has mass $\beta$ for each shifted Pauli observation and $\kappa$ for each shifted binary observation. Normalize each to probability one and add the half log likelihood ratios. Under these measures the increments are independent and symmetric. Their sum $Z$ gives the conditional entropy as $\beta^w\kappa^s\mathbb E F(Z)$, where
$$
 F(t)=\cosh t\ln(2\cosh t)-t\sinh t.
$$
Indeed the fair output law differs from the geometric mean by the factor $\cosh t$, and the remaining factor is the posterior entropy. Since $F-F''=\operatorname{sech}$, the transform with kernel $e^{-ikt}$ is $\pi/[(1+k^2)\cosh(\pi k/2)]$ by the beta integral. It is positive and integrable. With real single-step characteristic functions $\phi,\psi$ for the Pauli and binary observations, Fourier inversion uses the factor $\phi^w\psi^s\le\phi^{16}$ pointwise, proving (4).

The [integer check](check.py) gives $K_{16}/\beta^{16}<0.249$. Summing (4) bounds the first increment divided by $\beta^w$ by
$$
                         0.249\prod_j(1+\kappa^{s_j}).
$$
For $l=\lfloor w/2\rfloor\ge8$, write $m_j=2d_j$, so $d_j\ge1$, $\sum_jd_j\le l$ and $s_j\ge l-d_j$. Also $\kappa<2/3$. With $t\ge1$ neighbors, convexity and monotonicity of $d\mapsto\ln(1+(2/3)^{l-d})$ maximize the resulting sum by taking $t-1$ ones and one $l-t+1$. The product is therefore at most
$$
             (1+(2/3)^{t-1})(1+(2/3)^{l-1})^{t-1}.
$$
Its log is convex in $t$ on $[1,l]$. The endpoint values of the product are $2$ and $(1+(2/3)^{l-1})^l\le(1+(2/3)^7)^8<2$. For the inequality use $\ln(1+cx)/\ln(1+x)\le c(1+x)$ for $c=2/3$ and $0<x\le(2/3)^7$, by the elementary upper and lower log bounds, and $(l+1)/l\le9/8$. With no neighbors the product is one. Thus the first increment is at most $0.498\beta^w$ against at least $0.5\beta^w$ for the second. This completes (1).

## Rate implication

For a reliable family obeying the global hypothesis with maximum check weight $W$, put $\eta=10^{-3}\beta^W$. Equation (2) gives $g(S)\le-\eta(n-k)$. Data processing through recovery and conditional entropy continuity as in [#4330](https://github.com/OpenRSI-Foundation/physics-commons/issues/4330) give
$$
       \limsup k/n\le 1-H(P_p)/(\ln2-\eta)<1-H(P_p)/\ln2
               \qquad(0<p\le p_b).
$$
The local inequality (1) also applies to finite inner codes regardless of how they would be concatenated. No distance or asymptotic reliability hypothesis enters it.
