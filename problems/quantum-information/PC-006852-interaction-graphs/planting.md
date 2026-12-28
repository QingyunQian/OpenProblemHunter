# A commuting family of rows that detects every bounded-degree relation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This proves properties 1–4 in the [rigidity theorem](rigidity.md). Throughout, logarithms without subscripts are natural. The parameters are
$$
 s=\lfloor n^{1/6}/\sqrt{\log n}\rfloor,\quad
 \epsilon=1/(128s),\quad
 m=\lfloor n/(s^2\sqrt{\log n})\rfloor.
$$
In particular
$$
 m=o(n\epsilon^2),\qquad
 m/(s^4(\log n)^2)\longrightarrow\infty,\qquad
 m\epsilon^2/\log n\longrightarrow\infty.                       \tag{2}
$$
Only sufficiently large $n$ is considered. Draw $m$ rows independently, using independent sites with probabilities $1-\epsilon,\epsilon/3,\epsilon/3,\epsilon/3$ for $I,X,Y,Z$. Condition on the event $\mathcal D_m$ that they commute pairwise. Phases play no role in this construction.

## Cost of conditioning on commutation

For any $u\le m$ rows and $N\ge\lfloor n/2\rfloor$ sites, their vector of $\binom u2$ pairwise commutation bits from those sites has point probabilities
$$
                     (1+o(1))2^{-\binom u2},                    \tag{3}
$$
uniformly in the target vector, $u$ and $N$. In particular the law on any specified set of at most $\lceil n/2\rceil$ sites, after conditioning on $\mathcal D_m$, differs by a multiplicative $1+o(1)$ from its original law. Given a realization on that set, the complementary sites have to produce exactly one prescribed commutation vector, so this follows by taking a ratio in (3).

To prove (3), index a Fourier character by a binary symmetric matrix $D$ of zero diagonal, with the selected pairs above the diagonal. Write $x,z$ for the two binary columns at one site, using $Y=(1,1)$. Its sign is $(-1)^{x^{\mathsf T}Dz}$. Conditional on $x$, the $z_j$ are independent. For $x_j=1$ the bit is fair, and otherwise it is one with probability $\epsilon/(3-2\epsilon)$. Thus the absolute character mean is at most
$$
            \mathbb E_x(1-2\epsilon/3)^{|Dx|}.
$$
If $D$ has rank $r$, keep just $r$ independent output rows of $D$ in this bound. Select each of these rows independently with probability $\theta=2\epsilon/3$. The new expectation is the probability all selected output bits are zero. For $j$ selected rows, condition on the input bits other than $j$ pivot bits. The required values of the pivot bits are then determined. They have independent Bernoulli$(\theta)$ laws. The probability is at most $(1-\theta)^j$. Averaging over the selection bounds the original absolute character mean by $(1-\theta^2)^r$.

There are at most $2^{2ur}$ matrices of rank $r$ by rank factorization. Across the $N$ independent sites the sum of absolute nontrivial Fourier coefficients is at most
$$
              \sum_{r=1}^u 2^{2ur}\exp(-N\theta^2 r)=o(1)
$$
by (2). Fourier inversion proves (3). This rank estimate avoids a union bound treating all nontrivial characters alike.

## Weights and detection

For a fixed nonempty sum of $t$ distinct rows, the unconditioned probability of a nonidentity label at one site is
$$
             p_t=\tfrac34\left(1-(1-4\epsilon/3)^t\right)
                 \ \ge\ \tfrac12\min(t\epsilon,1).
$$
The formula follows by taking the three nontrivial binary characters at one site. For the inequality use $1-e^{-4v/3}$, concavity for $0\le v\le1$ and monotonicity beyond. Apply ordinary multiplicative Chernoff bounds separately on two halves of the coordinates, using (3) to transfer each estimate. With conditional probability tending to one, simultaneously for every nonempty set $T\subseteq[m]$,
$$
 \left|\sum_{r\in T}P_r\right|\ge \frac n4\min(|T|\epsilon,1),
 \qquad |P_r|\le 2n\epsilon\quad (1\le r\le m).                  \tag{4}
$$
Indeed the failure probabilities on a half are $\exp(-\Omega(n\epsilon))$ per sum, and $2^m$ choices suffice. This proves independence of the rows as well.

For each $r$ and nonempty $T$ excluding $r$, the sum on $T$ is independent of row $r$ before conditioning. At a site it is nonzero while $P_r$ is zero with probability $(1-\epsilon)p_{|T|}\ge\epsilon/2$. Here $p_t\ge p_1=\epsilon$. Using just one half of the coordinates and (3), the probability that any such sum is supported inside $\operatorname{supp}P_r$ tends to zero by the same union bound. A sum involving $r$ can first have $P_r$ removed. This proves property 1. The failure probability for a given pair of sites in property 2 is at most $(1+o(1))(1-\epsilon^2)^m$. Sum over the pairs.

For property 3, first work without conditioning. If $Q$ acts anywhere off $i$, require $P_r$ to be identity at $i$ and anticommute with the part of $Q$ off $i$. The latter probability for $a\ge1$ nonidentity factors is $(1-(1-4\epsilon/3)^a)/2\ge2\epsilon/3$. If $Q$ acts only at $i$ with a different label, require the label of $\sigma_i$ there. In both cases success probability is at least $\epsilon/3$ independently across rows. Fewer than $m\epsilon/8$ successes have probability $\exp(-\Omega(m\epsilon))$. Only $s+1$ specified sites are needed for this event, so (3) applies. There are $\exp(O(s\log n))$ choices including the coordinate, the label and $Q$. Their total failure probability tends to zero by (2).

## Uniform control over all relations

Fix a relation $\Gamma$ as in property 4. Only $ns$ target blocks can be used, since there are at most $ns$ incidences. Rename those blocks by integers up to $ns$. The total number of such relations, modulo this renaming, is at most
$$
                    (1+n^2s)^{ns}=\exp(O(ns\log n)).
$$
This bound is independent of the number of actual blocks. For a particular target block $b$ write
$$
             \Delta_b(D)=D\cup\Gamma_b(D).
$$
Both degrees of this **one-block** augmented relation are at most $s+1$.

On (4), a bad row $r$ has witnesses $b_r$ and a nonempty set $T_r\subseteq[m]\setminus\{r\}$ such that
$$
 Q_r=\sum_{j\in T_r}P_j,\qquad
 \operatorname{supp}Q_r\subseteq\Delta_{b_r}(\operatorname{supp}P_r).
                                                                    \tag{5}
$$
Indeed, if necessary remove $r$ from a witnessing sum by adding $P_r$, which explains the augmentation. By (4),
$$
 \frac n4\min(t_r\epsilon,1)\le |Q_r|\le 2n\epsilon(s+1),
 \qquad t_r=|T_r|.
$$
Hence $1\le t_r\le8(s+1)$ and $|Q_r|\ge nt_r\epsilon/4$.

Suppose there are at least $m\epsilon/16$ bad rows. By dividing the possible values of $t_r$ into dyadic ranges there are $\Omega(m\epsilon/\log n)$ bad rows in one range $t\le t_r<2t$. On this set draw arcs from $r$ to its witnesses in $T_r$ that belong to the same set. Out-degree is below $2t$. The underlying undirected graph has an independent set $I$ of size
$$
               j\ \ge\ c\,m\epsilon/(t\log n)                    \tag{6}
$$
for an absolute $c>0$. For instance every induced subgraph has average degree at most $4t$, so repeatedly choosing a minimum-degree vertex and deleting it and its neighbors gives the bound. Now $T_r\cap I=\varnothing$ for every $r\in I$.

**Probability for fixed choices.** Fix $\Gamma,t,I,(T_r,b_r)_{r\in I}$ satisfying these combinatorial conditions. Expose the rows outside $I$ in the **unconditioned** product law. All $Q_r$ for $r\in I$ are then determined. We require that the outside rows commute and that each $Q_r$ have weight at least $nt\epsilon/4$. Given any such outside realization, hitting a particular site of $\operatorname{supp}Q_r$ in (5) requires some nonidentity in a specified set of at most $s+1$ sites of the independent row $P_r$. Its probability is at most $(s+1)\epsilon\le1/64$. Each site of that row enters at most $s+1$ of these tests.

We use the [read-$k$ form of Finner's inequality, Lemma 3.3](https://eccc.weizmann.ac.il/report/2013/044/download/#page=6). For indicators built from independent variables with at most $k$ tests per variable, the probability of passing all tests is at most the product of the individual probabilities raised to $1/k$. Indeed integrate one variable at a time with Hölder exponents $k$, padding with unit functions when needed. Each affected function is replaced by its $L^k$ norm in that variable. Iteration gives its full $L^k$ norm. Therefore the probability for a single $r$ is at most
$$
           (1/64)^{|Q_r|/(s+1)}\le\exp(-c_1 nt/s^2)
$$
for an absolute $c_1>0$. The selected rows are still mutually independent. Multiply these bounds and the probability that the outside rows commute, then divide by $\Pr(\mathcal D_m)$. Using (3), the conditional probability of (5) for these choices together with (4) is at most
$$
 (1+o(1))\,2^{\binom m2-\binom{m-j}2}\exp(-c_1jnt/s^2)
 \ \le\ (1+o(1))\,2^{mj}\exp(-c_1jnt/s^2).                    \tag{7}
$$
No independence after conditioning has been assumed. We kept the commutation constraints on the outside rows to avoid paying for all pairs among them.

**Summation.** For a fixed relation, $j$ and $t$, there are at most $m^j(2^m ns)^j$ choices of $I$ and the witnesses. Their logarithm and the $mj\log 2$ cost in (7) are $o(jnt/s^2)$ by (2). For large $n$ the remaining negative exponent has magnitude at least a constant times
$$
          jnt/s^2 \ \ge\ c\,nm\epsilon/(s^2\log n)
                 \ =\ \Omega\!\left(\frac{nm}{s^3\log n}\right).
$$
By (2) this dominates $ns\log n$, paying for **all** relations and the polynomially many choices of $t,j$. Thus even after conditioning, the probability of (4) and a failure of property 4 tends to zero. Together with the preceding estimates this proves the simultaneous existence claimed in [the theorem](rigidity.md).
