# Three binary edges with strong imaginary coherence

This example separates [the finite-cover theorem](proof.md) from the [local tests](https://github.com/QingyunQian/OpenProblemHunter/blob/f506ddc89b797ec6f26b35a57f609eae10961def/problems/PC-090201-bethe-selection/proof.md) **even with their [convexification](https://github.com/QingyunQian/OpenProblemHunter/blob/f506ddc89b797ec6f26b35a57f609eae10961def/problems/PC-090201-bethe-selection/fractional.md)** in [#2232](https://github.com/OpenRSI-Foundation/physics-commons/issues/2232). We use the constant-string construction in [Zhang and Cui's seven-edge example](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/920d3306f85b144e5de16c6e74e7ae8fc963598f/lift/example.md) and their [degree-three bifurcation calculation](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/fb9c596438b2482c06d8aa18a34399dcbb4e3066/gram/bifurcation.md).

Take two vertices with three labeled binary edges. At both, use identity except for the principal block on $000,111$,
$$
 \begin{pmatrix}11/2&5i\\-5i&11/2\end{pmatrix}.
$$
The block eigenvalues are $1/2,21/2$. Partial transposition of one leg gives a principal block with eigenvalues $1\pm5$, excluding a decomposition into positive product matrices. The active size is three. The one-sheet average is $2(11/2)^2+6-50=33/2$, while its diagonal part is $133/2$. Despite this cancellation, the ratio at degree $n$ is $1+O(1/n)$ by the theorem.

## Fixed points and values

Every fixed point is diagonal by Section 5. Write $p$ for the probability of symbol one and $c=9/2$. At either vertex, if the third input is fixed at probability $q$, the output odds on the first leg as a function of the second input odds $t$ are
$$
 F_q(t)=\frac{1+(1+cq)t}{1+c(1-q)+t}.
$$
The derivative of $\log F_q(t)$ in $\log t$ is a difference of two numbers strictly between zero and one. Comparing a pair of outgoing legs therefore strictly reduces any nonzero log-odds difference of the corresponding incoming pair, which cannot hold in both directions at a fixed point. Thus all messages in each direction agree. The common update $(1+cp^2)/(2+cp^2+c(1-p)^2)$ is increasing, so there is no two-cycle of distinct probabilities. The fixed equation is $(1-2p)(1-cp(1-p))=0$. Consequently
$$
 b(p)=\frac{[1+c(p^3+(1-p)^3)]^2}{[p^2+(1-p)^2]^3},\quad
 b(1/2)=289/8,\qquad b(1/3)=b(2/3)=729/20>289/8.
$$
The $n$th-root limit is $729/20$. Both maximizers have nonuniform marginals on every edge.

## Why the earlier tests cannot certify a maximizing assignment

Use $p=2/3$ by bit symmetry (the phase sign does not affect either test). The filtered vertex state is $\rho=(\sqrt m)^{\otimes3}G(\sqrt m)^{\otimes3}/(5/2)$ for $m=\operatorname{diag}(1/3,2/3)$ and the leg marginal is $\sigma=\operatorname{diag}(1/5,4/5)$. Its spectrum is simple, so the Schmidt basis freedom only reorders or rephases the symbols. For either vertex let $a_j\in[0,1]$ be its exponents, $A=\sum_j a_j$, $S=\bigotimes_j\sigma^{-a_j/2}$.

* In test 1, if the set of tested legs includes all three and $A>0$, commutation fails since the coherence connects different eigenvalues of $S$. With at most one positive exponent, $A\le1$. For two positive exponents the only remaining option is to test precisely those legs. In their diagonal marginal the ratio of the $00$ and $01$ entries is $5/4$, as is the ratio of the $00$ and $10$ entries. Common ordering after multiplication by $S^2$ and $S^{-2}$ requires $4^{a_j}\le5/4$ on either tested leg. Otherwise the two entries have opposite strict orders. Hence both exponents are below $1/2$.
* In test 2, the trace norm of $S^{-1}\rho S-\rho$ is at least the growing entry magnitude $(4\sqrt{2}/27)(2^A-1)$. For $A\ge1$ even this lower bound times the test constant $12$ exceeds one, whereas $8\lambda_{\min}(\rho)\le1$.

Thus every vector certified by the two tests satisfies $A\le1$. The same linear bound survives convexification. The two ends together can supply at most two, but a valid split requires three. This only rules out those sufficient tests for this presentation.

## Independent finite checks

[check.py](check.py) compares direct sums over paired assignments against a calculation by types. To see the formula, write $D_j=D_j^{\rm cl}$ and $D_0=1$. For diagonal assignments, record the three numbers of ones on the labeled edges. If $P(z)=\sum_x g(x)z^x$, the type formula reduces to
$$
 D_j=\sum_a\frac{([z^a]P(z)^j)^2}{\prod_{i=1}^3\binom j{a_i}}.
$$
For a pair of assignments each vertex either stays unchanged, flips from all zero to all one, or flips in reverse. The three groups must match separately on all three edges. For group sizes $j,u,v$ summing to $n$, there are $\binom n{j,u,v}^2$ choices of groups and probability $\binom n{j,u,v}^{-3}$ of respecting them. The unchanged group has independent uniform restricted matchings and each pair of flipped vertex factors contributes $-25$. Thus
$$
 Z_n=\sum_{j+u+v=n}\frac{D_j(-25)^{u+v}}{\binom n{j,u,v}} .
$$
The direct computation fixes the first matching to identity by relabeling one side and loops over the other two permutations and all compatible ket and bra strings, including imaginary entries with their signs. It does not use the three-group formula. All finite calculations are checks only.
