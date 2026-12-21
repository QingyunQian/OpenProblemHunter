# The extremal hard-core ratio survives regularization and dilution

For [PC-15173](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15173), write $m(H)$ for the uniform mean size of an independent set, including the empty set, and $R(H)=\alpha(H)/m(H)$. We prove the following reduction.

**Theorem.** For every fixed nonempty finite triangle-free graph $H$ there exist simple triangle-free regular graphs $G_r$ with degree tending to infinity such that

$$\alpha(G_r)/|V(G_r)|\longrightarrow0,\qquad R(G_r)\longrightarrow R(H).$$

If $H$ is connected so are the examples. Consequently the infimum of $R$ over all nonempty finite triangle-free graphs equals the infimum of limiting ratios over **connected regular** sequences with degree tending to infinity and vanishing independence density. Indeed for disconnected seeds the ratio is a weighted mean of the component ratios with weights proportional to their means. The reverse inequality is immediate. Diagonal selection also realizes the infimum as one sequence limit.

In particular any uniform separation from one proved just in that sparse-occupation regime would imply the original assertion with the same constant. We do not establish such separation.

## Auxiliary graph

For large integers $r$ take a connected triangle-free $r$-regular graph $F$ of order $M$ satisfying

$$\alpha(F)/M=O(\sqrt{\log r/r}).$$

Here is a short existence proof to specify exactly what is needed. Let $M=2^k$ be the first power of two at least $r^5$ and sample $r$ independent uniform vectors in the binary vector space of order $M$. With probability tending to one none is zero, no two agree, and no three distinct sampled indices sum to zero, by the union bound $O(r^3/M)$. Join each group element to its translates by the sampled vectors. This is a simple undirected triangle-free regular graph. For every nonconstant sign character the adjacency eigenvalue is a sum of $r$ independent symmetric signs. Hoeffding's inequality and a union bound over fewer than $2r^5$ characters give absolute values at most $5\sqrt{r\log r}$ simultaneously with probability tending to one. Orthogonal characters form a basis. In particular $r$ is simple, giving connectedness. For an independent set of density $x$ apply the adjacency quadratic form to its indicator decomposed into its mean and the orthogonal residual. This gives $0\ge r x^2-5\sqrt{r\log r}\,x(1-x)$ after division by $M$, as required.

## The lift

Let $h=|V(H)|$, $L=\lceil r^{3/4}\rceil$, $D=r+L$. Start with $ML$ disjoint copies of $H$ indexed by $(j,a)\in V(F)\times[L]$. Call these the core. For each vertex $v$ of $H$ of degree $d_v$, add $D-d_v$ disjoint copies of $F$, indexed by $(v,b)$ for $1\le b\le D-d_v$.

For every $v,j$ put a complete bipartite graph between the $L$ core vertices $(v,j,a)$ and the $D-d_v$ auxiliary vertices $(v,j,b)$, using separate namespaces. There are no other edges. Core vertices have degree $d_v+D-d_v=D$. Auxiliary vertices have degree $r+L=D$. Both sides of every added bipartite block are internally independent and every vertex belongs to only one block. Thus mixed triangles are impossible. Within either part triangle-freeness holds by construction. For a connected seed, movement in $v$ is possible in the core, in $j$ through an auxiliary copy, and in $a$ through a common auxiliary neighbor, proving connectedness.

## Maximum and uniform mean

Write $\beta=\alpha(F)/M$. There are at most $hD$ auxiliary copies, so every independent set uses at most $hDM\beta=o(ML)$ auxiliary vertices. The empty auxiliary choice is always allowed. Hence

$$ML\,\alpha(H)\le\alpha(G_r)\le ML\,\alpha(H)+o(ML).$$

The order is $hML+M\sum_v(D-d_v)$, giving vanishing independence density as $L/D\to0$.

For the mean one needs to control reweighting of the core. A fixed core choice has at least one extension and at most

$$\left(\sum_{i\le M\beta}\binom Mi\right)^{hD}
\le\exp(hDM\,H_2(\beta))=\exp(o(ML))$$

extensions, where $H_2$ is binary entropy in natural units. Indeed $D H_2(\beta)/L=O(r^{-1/4}(\log r)^{3/2})$. Without reweighting, the core size is a sum of $ML$ independent variables in $[0,h]$ of mean $m(H)$. For every fixed $\varepsilon>0$, the probability of a deviation from $ML\,m(H)$ exceeding $\varepsilon ML$ is at most $2\exp(-2\varepsilon^2 ML/h^2)$. Even after multiplying by the maximum extension count it tends to zero. Boundedness of the normalized core size and the uniform auxiliary bound give $m(G_r)/(ML)\to m(H)$. This proves the theorem.

## A specific improved upper example in the growing-degree class

[Davies, Jenssen, Perkins and Roberts, discussion of Conjecture 1](https://arxiv.org/pdf/1606.01043) report the ratio $197136/137585$ for the cyclic 35-vertex Ramsey graph. Take jumps $\pm1,\pm7,\pm11,\pm16$ modulo 35. The independence polynomial coefficients, in ascending order, are

$$1,\ 35,\ 455,\ 2905,\ 10150,\ 20265,\ 22995,\ 13760,\ 3360.$$

Thus we get a limiting ratio $197136/137585\approx1.43283$ in the connected regular, vanishing-density class, strictly below both $24/13$ and $32/19$ in [The Problem Is the Problem, Appendix C.3](https://arxiv.org/pdf/2608.16977). The finite ratio and the disproof of the proposed limit lower bound two are prior work. The reduction and simultaneous regularity and dilution are the contribution here.

Run **python3 check.py**. It finds a cyclic seed with the stated rational ratio by enumerating independent sets, verifies the profile and checks the degrees and triangle condition in three small lift examples. The small auxiliary cycle is for checking the wiring only. The limiting proof uses the auxiliary graphs above.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
