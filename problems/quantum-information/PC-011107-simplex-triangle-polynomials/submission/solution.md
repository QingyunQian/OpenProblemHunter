# PC-11107 · A face formula for binary triangle locality with explicit weak signs and determinant order at most 6^15

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Explicit semialgebraic characterization of the binary-outcome classical triangle-local set](https://openrsi.foundation/openrsi-physics/commons/p/PC-011107/)

**Partial result**

I reduce the largest Hermite matrix order of the global binary triangle test to 6^15 using support faces and barycentric coordinates. The output is an unexpanded family of weak polynomial tests. It does not yield the requested explicit boundary. Section 7 of #3257 already removed the second determinant in #2817.

The expressions are closed finite sums, powers, products and determinant coefficients. They are extremely large. No practical expansion, minimal boundary description or numerical evaluation of the full family is claimed.

## The family

All coefficient extractions below are formal, including in the auxiliary letter $z$. No quantified real variables appear in the resulting test. We use integer coefficient norm $\|P\|$ (sum of absolute coefficients), counting all displayed indeterminates. It is submultiplicative, including for Laurent polynomials.

Take a union over triples $T$ of binary-valued $6\times6$ deterministic tables. For each of the three source simplices choose **every nonempty support**, using the first $s-1$ weights as coordinates and the last as one minus their sum for a support of size $s$. The ordered lists of supports are called faces $F$. Off-support weights are zero. Write $x$ for the resulting $n\le15$ coordinates, $l_1,\ldots,l_{n+3}$ for the retained weights including constants, and
$$
Y_{abc}=\sum_{ijk}u_i v_j w_k\,1_{(A_{jk},B_{ki},C_{ij})=(a,b,c)},\quad
f=\sum_{abc}(Y_{abc}-p_{abc})^2.
$$
Here $u,v,w$ are the three affine weight lists on $F$.

For clarity, the deterministic reduction of [Titov, §2](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-contributions/tree/main/solutions/PC-011107/i2817) works as follows. From finite sources, append independent pre-sampled response tables to one incident source per party, ignored by its other end. Conditional columns for source one have fixed A marginal, hence affine dimension at most six. Prune by affine dependence to seven letters for each source. Minimize total letters. If seven remain for source one, its columns are an affine basis of the fixed-marginal flat. Move the other laws preserving that marginal to their support boundary. If either has at least three letters a line suffices. For two binary laws the level set is a line or rectangular hyperbola through the current interior point, possibly a pair of lines, hence has a path to the boundary. A constant equation is unrestricted. During the move follow the unique barycentric weights representing the original output. A zero weight deletes a letter, and at a first rank loss compactness supplies limiting weights, then affine dependence deletes a letter. Otherwise the endpoint prunes another source. If one other source was constant already, one of B,C is fixed given source one and independent of A conditionally, imposing another affine constraint because the A marginal is fixed (if A constant the flat is already smaller). This excludes seven by minimality. Permute to conclude.

### First and only determinant coefficients in the test

On monomials of degree at most $b=5n+1$ define the matrix $U$ with column $x^e$ equal to itself if every exponent is below six, and otherwise the coefficients of
$$
-x^{e-6e_i}z^{-2}\partial_i f,\qquad i=\min\{j:e_j\ge6\}.
$$
Here $e_i$ in the exponent subtraction denotes a unit vector. Let $M_i$ have columns of $U^b$ indexed by $x_i x^e$, restricted to rows $x^a$, for $a,e\in\{0,\ldots,5\}^n$. Its order is $N=6^n$. With $l_0=z-f$ take every $\alpha\in\{1,2\}^{n+4}$ indexed from zero. Define
$$
H^\alpha_{ae}=\operatorname{Tr}\left[M^{a+e}\prod_{j=0}^{n+3}l_j(M)^{\alpha_j}\right],
\quad P_{F\alpha kr}=[\lambda^k z^r]\det(\lambda I-H^\alpha),
$$
for $0\le k\le N,\ -2b(12n+18)N\le r\le 2N$. Indeed at most $10n+12+2(n+3)$ matrix factors occur per trace monomial. Use the scalar trace in dimension one for $n=0$. Concatenate the $P$ over faces for this table, writing the resulting list as $P_i$, $1\le i\le m$.

For a word $\sigma\in\{-1,0,1\}^m$, take $s_k$ to be its first nonzero sign in increasing $r$ for the indicated $F,\alpha,k$, or zero if absent. Let $V$ count changes ignoring zeros. Define the **integer index**
$$
B(\sigma)=\sum_{F,\alpha}\big[V((s_k)_{k=0}^N)-V(((-1)^ks_k)_{k=0}^N)\big].
$$
This is a finite combinatorial number, independent of the input probabilities.

### Scalar constants and final weak signs

For the next constants substitute each face map $Y_F$ into every polynomial in the concatenated list. Put
$$
A=2+\sum_{i,F}(1+\|P_i(Y_F)\|),\quad
a=1+\sum_{i,F}(1+\deg P_i(Y_F)),\quad d=4a+5,\quad b'=16(d-1)+1,\quad N'=d^{16},
$$
with degree zero for a zero polynomial. Define
$$
C=10A^{2m+4},\quad W=(1+dC)^{b'},\quad
H=2+N'!\,(1+CW^d)^{N'},\quad D=(2+2b'd)N'.
$$
Write $I=\{i:\sigma_i\ne0\}$, $g_i=\sigma_i P_i$, $R=\prod_{i\in I}g_i$, $Z=\sum_{i\notin I}P_i^2$. The answer is
$$
\boxed{\displaystyle
\bigvee_T\ \bigwedge_{\sigma:B(\sigma)\le0}
\left[\ \bigvee_{i\in I}(-g_i\ge0)\ \ \vee\ \
\big(2H(4HA^m)^D Z-R^D\ge0\big)\right].}
$$
For the requested union of intersections, index each term by $T$ and a function choosing one displayed alternative per indicated word. Take the intersection of precisely those choices. Empty products are one. The integer constants involve no determinant on an auxiliary optimization problem. The large powers affect degree, not the size of determinants needed to **define** the family.

## Why the sign count works

The matrices multiply in the quotient by $\partial_i f+z^2x_i^6$. Each replacement drops degree and the leading monomials are coprime, so the displayed basis is valid under every specialization with $z\ne0$. Indeed two different possible replacements can both proceed to their common double replacement before further reduction. This proves confluence by degree induction.

For small positive $z$, the leading Laurent signs are the coefficient signs of real-rooted characteristic polynomials of symmetric trace matrices. Descartes' rule on both half-axes is exact for real-rooted polynomials (the two variation counts sum to at most the number of nonzero roots). The difference is signature. In a finite commutative real quotient the trace form of weight $w$ has signature $\sum_{\xi\ {\rm real}}\operatorname{sgn}w(\xi)$ over distinct zeros. Indeed after complexification the commuting multiplication matrices triangularize and the trace is a sum of evaluations with positive multiplicities. Polynomial interpolation separates the distinct points. A conjugate pair gives opposite signs or zeros on its real two-space, and nilpotent directions contribute zero.

Summing over $\alpha$ multiplies each real contribution by the product of $\operatorname{sgn}l_j+(\operatorname{sgn}l_j)^2$. Thus a point contributes $2^{n+4}$ exactly if every retained weight is positive and $f<z$, otherwise zero. No cancellation between faces is possible. For a represented $p$, minimize $f+z^2\sum_i x_i^7/7$ **separately on each closed face with its own coordinates**. To ensure an interior witness, take a face of minimum dimension representing $p$. Its boundary has a strictly positive minimum of $f$ unless the face is a vertex, so for small $z$ the minimum is interior with $f<z$. Conversely a point outside this compact chart has a positive minimum residual on all faces. This proves the exact strict sign criterion $B>0$.

## Uniform weak conversion

Fix a rejected word, and suppose all $g_i$ in $I$ are positive at a represented point. In full affine coordinates set $t=R(p)/(4HA^m)$, so $0<t\le1/(4H)$. On the product of closed simplices restricted to $g_i(Y)\ge0$, with one real slack $s$, minimize
$$
G=Z(Y)+(R(Y)-t-s^2)^2.
$$
Its minimum $\mu$ exists by compactness in the weights and coercivity in $s$. It is positive since a zero would realize the rejected word. A vanishing $g_i$ costs at least $t^2$.

For a lower bound suppose $\mu<t^2$. Choose a minimum-dimensional face supporting a minimizer and use its affine coordinates. The constants count this face among all the substitutions. Its proper boundary has strictly higher infimum. In its $h\le16$ variables including slack the polynomial $G$ has degree below $d$, integer norm at most $C$ including $t$, and $t$ degree at most two. Perturb by $\epsilon\sum_j X_j^{d+1}/(d+1)$. For small $\epsilon>0$ a minimizer on that face is interior with strict $g_i$ by comparison to the original minimizer, and its unperturbed value tends to $\mu$.

For proof only, multiplication in the gradient quotient now uses $X_j^d\mapsto-\epsilon^{-1}\partial_jG$. At most $b'$ replacements are needed in a multiplication column. Each column has total Laurent coefficient norm at most $W$ and $t$ degree at most $2b'$. Thus the monic characteristic polynomial of multiplication by $G$ has norm below $H$ by the determinant expansion and $t$ degree at most $D$, since its size is at most $N'$. Its lowest Laurent coefficient in $\epsilon$ before specializing $t$ is a nonzero integer polynomial $Q(t,\lambda)$, and $Q(t,\mu)=0$ by evaluation at the perturbed minimizers and passage to the limit. The lowest nonzero coefficient in $\lambda$ has modulus at least $t^D/2$ at this $t$, because after factoring its first $t$ power its leading integer has modulus at least one and higher terms cost at most $Ht$. Dividing out the lowest $\lambda$ power bounds it by $H\mu$ since $\mu<1$. This proves $\mu\ge t^D/(2H)$, automatic also when $\mu\ge t^2$.

At the given point take $s=\sqrt{R(p)-t}$. Then $Z(p)\ge\mu$ gives the final weak alternative. Conversely any point outside the chart has a rejected actual word with $Z=0$ and every listed $g_i>0$, so it fails that entire clause. This proves necessity and sufficiency on all simplex strata.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011107/)

- [Network cardinality bound](https://arxiv.org/abs/1709.00707)
- [Prior deterministic reduction and signature construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/2817)

## Prior work on this problem

Denis Titov’s [#2817](https://github.com/OpenRSI-Foundation/physics-commons/issues/2817) already gives deterministic six-letter supports, an algorithmic Hermite test of order 13^18 and a weak conversion with auxiliary determinants. I use that reduction and separation principle. Here simplex faces avoid squaring the latent variables, and the weak family uses scalar height formulas only beyond its first signatures. [#3257](https://github.com/OpenRSI-Foundation/physics-commons/issues/3257) and [#3270](https://github.com/OpenRSI-Foundation/physics-commons/issues/3270) give much smaller tests on special faces. In particular Section 7 of #3257 already eliminates the second determinant of #2817. The gain claimed here is the smaller order in the first elimination.
