# How many dimensions must bypass the middle rounds?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This is a partial result for [PC-90445](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90445). The inverse construction of [Zhu, Lin, Zheng and Wang, Lemma 4.7](https://arxiv.org/abs/2612.26879v1) and [Yu and Qian, §§2–3](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-90445/proof.md) separates two small tails of an elementary abelian group algebra from a middle computation. Section 3 of the latter note gives a lower bound for one degree interval. Here we allow arbitrary binary spaces, arbitrary intermediate changes of basis and payments of lost dimension at any round. A second bound below already holds for powers of individual three-term operators using common input and output spaces. The [companion result](inverse.md) shows what changes if spaces are chosen separately for each operator.

## An exact minimum

Let
$$
 B=\mathbb F_2[y_0,\ldots,y_{m-1}]/(y_0^2,\ldots,y_{m-1}^2),
 \qquad I=(y_0,\ldots,y_{m-1}),\qquad N=b\,2^m.
$$
Write $IV$ for the linear span of all products of elements of $I$ with vectors in a binary subspace $V$ of $B^b$. In particular $V$ need not be a module. Each step propagates the span of the possible errors. Suppose $0\le z\le m$, $V_0,\ldots,V_z\subseteq B^b$, and nonnegative losses $r_0,\ldots,r_z$ satisfy
$$
 \dim V_0\ge N-r_0,\qquad
 \dim V_{j+1}\ge \dim(IV_j)-r_{j+1}\quad(0\le j<z),\qquad
 V_z=0.
$$
Even the location of the new space can be chosen freely at each step. Then the exact minimum of $\sum_j r_j$ is
$$
             b\,M(m,z),\qquad
 M(m,z)=\sum_{k=0}^{m-z}\min\left\{\binom{m}{k},\binom{m}{k+z}\right\}.             \tag{1}
$$
For example, with only input and output losses the result applies if $I^zV_0\subseteq W$ and one pays $\operatorname{codim}V_0+\dim W$ for $z\ge1$. The step condition also covers a common schedule that has to absorb multiplication by every $y_i$ and their higher multiples. The proof of the lower bound uses just the span of the single-variable multiples at each step. Thus the same optimum holds with that smaller propagation rule.

**One step.** Put $n_k=b\binom mk$, $n_{m+1}=0$, $P_k=\sum_{u=k}^m n_u$. Order the monomial basis in each copy by increasing degree and then by decreasing integer mask, ordering the copies first. Use first nonzero coordinates as pivots of an echelon basis of $V$. Let $\alpha_k$ be the fraction of the $n_k$ positions which are pivots. If a pivot has mask $S$ and $i\notin S$, multiplying its vector by $y_i$ gives pivot $S\cup\{i\}$ in the same copy. The other terms either vanish or stay later in the order. A uniform $(k+1)$-set in a uniform copy, with a uniformly random element removed, gives a uniform $k$-set in a uniform copy. So at least the fraction $\alpha_k$ of level $k+1$ can serve as leading positions of $IV$. Distinct leading positions give independent vectors. Hence
$$
  \dim IV\ge\sum_k n_{k+1}\alpha_k,\qquad
  \dim V=\sum_k n_k\alpha_k.
$$
For $0\le u<m$ and a slope $s$ between $n_{u+1}/n_u$ and $n_u/n_{u-1}$ (upper endpoint infinite at zero), this implies
$$
                    \dim IV\ge P_{u+1}+s(\dim V-P_u).            \tag{2}
$$
Indeed the ratios decrease with the level. In the linear expression with coefficients $n_{k+1}-s n_k$ a minimizer fills levels $k\ge u$ and empties the rest.

**Telescoping.** The case $z=0$ is immediate. Otherwise put $c=(m-z)/2$, $a=\lceil c\rceil$. For step $j$ use $u=a+j$ and
$$
                      s_j=\frac{m-c-j}{c+j+1}.
$$
This is an allowed slope in (2), including at half-integer $c$. These positive numbers decrease with $j$ and $s_j s_{z-1-j}=1$. Their product is one and every prefix product $q_j=\prod_{t<j}s_t$ is at least one. Apply (2), subtract $P_{a+j+1}$ and divide by $q_{j+1}$. Summing gives
$$
        -P_{a+z}\ge N-P_a-r_0-\sum_{j=0}^{z-1}r_{j+1}/q_{j+1}.
$$
Thus the total loss is at least $N-P_a+P_{a+z}=bM(m,z)$, the equality by binomial symmetry. Starting with $(I^a)^b$, propagating to $(I^{a+z})^b$ and discarding that whole image on the last step realizes equality. Here each exponent denotes an ideal power and the superscript $b$ denotes the direct product of $b$ copies.

**Scope.** In the middle-round construction a preconditioner $P$ satisfies $R=1+UP=0\bmod I$. For dyadic $z$ the trial inverse $P(UP)^{z-1}$ leaves residual $R^z$. A schedule using only the information that residual steps have entries in $I$, with all continuations allowed, is subject to (1). The proof permits free reorientation between rounds. A schedule can instead exploit the actual action of a specific $R$. The next calculation distinguishes uniformity over repeated powers from independent choices at each step.

## Common spaces for powers of sparse group operators

For a power of two $m\ge2$, let $A=\mathbb F_2^m$ with basis $e_0,\ldots,e_{m-1}$. The cyclic group $H=\langle h\rangle$ of order $m$ acts by $1+J$, with $Je_i=e_{i+1}$ and $Je_{m-1}=0$. This action has order $m$ by squaring. Put $G=A\rtimes H$ and $g=m2^m$. Use square brackets for group elements in the binary group algebra. For each $u\in A$ take the left multiplication operators
$$
              R_u=(1+[u])[h],\qquad U_u=1+R_u.
$$
Each $U_u$ has at most three group terms and its projection onto $H$ is the identity. These are instances of the algebraic inverse problem in Lemma 4.7 with $r=1$ and quotient period one. This cyclic quotient is used for a worst-case statement for the inverse lemma. It does not supply an expanding tower of codes.

For $1\le z\le m/2$, suppose two binary spaces $V,W\subseteq\mathbb F_2[G]$ satisfy
$$
                          R_u^z V\subseteq W\qquad\text{for every }u\in A.
$$
Each power uses just one value of $u$. Then
$$
           \frac{\operatorname{codim}V+\dim W}{g}
                 \ \ge\ 2^{-m/2}M(m/2,z).                       \tag{3}
$$
In particular a common pair of arbitrary spaces cannot confine these powers to inverse-polynomial tails in a bounded number of rounds.

To prove this, decompose into copies $\mathbb F_2[A][t]$ for $t\in H$, with $y_i=1+[e_i]$. This gives the algebra $B$ since $[u]=\prod_{i:u_i=1}(1+y_i)$. We have
$$
              R_u^z=\prod_{j=0}^{z-1}(1+[h^ju])\, [h]^z.
$$
Replace $V$ by $[h]^z V$ for the remainder of this argument. The multiplier before $[h]^z$ has no terms of degree below $z$. Its degree-$z$ part is
$$
        \prod_{j=0}^{z-1} L(h^ju)=\prod_{j=0}^{z-1} L(J^ju),
                  \qquad L(v)=\sum_i v_i y_i .
$$
The equality follows by a unit triangular change, since the square of a linear form is zero.

For every $z$-set $D=\{d_0<\cdots<d_{z-1}\}$ of **even** indices take $s_j=d_j-j$. These form a strictly increasing list of nonnegative indices. Sum the multipliers for $u$ ranging over the span of the $e_{s_j}$. In degree $z$ the surviving terms assign all $z$ distinct input indices to the $z$ shifts, once each. Indeed an assignment omitting an index occurs an even number of times. Out-of-range or repeated output indices give zero. The largest integer mask comes uniquely from matching the largest index to the largest shift, then the next largest to the next largest, and so on. The largest possible output index is their sum and requires that specific pair, and the sorted assignment is valid since it gives exactly $D$. Induction proves uniqueness. Thus this sum has leading monomial $y_D$.

Take the pivots of the rotated $V$ in the same order as above. For every pivot $S$ and even $z$-set $D$ disjoint from it, the corresponding sum of multipliers gives a vector in $W$ with leading position $S\cup D$ in the same copy. Fix the copy and the part of $S$ on odd indices. On the remaining $m/2$ indices the fraction of level $k+z$ reached this way is at least the pivot fraction on level $k$, by deleting a uniformly random $z$-subset. At each $k$ the missing pivots at level $k$ plus reached positions at level $k+z$ therefore number at least the minimum of the two level sizes. Summing these disjoint counts proves (3).

## Consequence for the order of the width

For any fixed $\gamma>0$, $2^{-m}M(m,z)=O(m^{-\gamma})$ requires $z=\Omega_\gamma(\sqrt{m\log m})$. Indeed $M$ is the number of masks outside the $z$ central levels. A binomial mode has mass $\Omega(m^{-1/2})$ by Chebyshev's inequality and unimodality. Up to $m/8$ from the mode the adjacent-ratio product gives mass at offset $t$ at least the mode mass times $\exp(-C(t+1)^2/m)$, by summing the logarithms of the ratios as in [Yu and Qian, §3](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-90445/proof.md). Summing a block of $\lfloor\sqrt m\rfloor$ positions just outside the central levels proves the claim. If that block lies beyond the stated range then the conclusion already holds. The same argument with $m/2$ gives the order in (3). Conversely central tails have inverse-polynomial relative size for a sufficiently large constant times $\sqrt{m\log m}$ by the binomial tail bound, and the degree cutoff works for all the powers in (3).

These are bounds on subspace dimensions and the number of rounds in the specified models. They do not lower-bound the CNOT complexity of an unrestricted choice of encoder.
