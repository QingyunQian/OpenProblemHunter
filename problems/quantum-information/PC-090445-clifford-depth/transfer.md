# An obstruction for two triangular circuit pivots

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This is a restricted negative result for [PC-90445](https://github.com/OpenRSI-Foundation/physics-commons/issues/3533). It concerns a possible use of two fast, geometrically layered classical circuits in a CSS encoder. The obstruction is a necessary condition on their cross terms. It uses no group action and allows arbitrary sparse connections between distant levels in the upward equations. A general Clifford encoder need not have this form.

## 1. Pivots and logical representatives

Work over $\mathbb F_2$. For the proposed CSS checks write
$$
 H_X=[M\ P\ X],\qquad H_Z=[Q^T\ N\ Z],\qquad
 MQ+PN^T=XZ^T.
 \tag{1}
$$
Both $M$ and $N$ are square invertible. Use register names $a,b,x$ for the columns, where $x$ has length $k$. These assumptions give full check ranks and exactly $k$ logical qubits. A vector $(a,b,x)\in\ker H_X$ is a $Z$ stabilizer precisely when
$$
 x+(N^{-1}Z)^T b=0.
 \tag{2}
$$
Indeed subtracting $H_Z^TN^{-T}b$ removes register $b$ and changes $x$ to (2)'s left side. If the latter vanishes too, $Ma=0$ forces the remaining register to vanish. On the opposite side every nonzero $x$ gives a nontrivial $X$ logical
$$
 (0,N^{-1}Zx,x).
 \tag{3}
$$
It has zero $H_Z$ syndrome and no nonzero $X$ stabilizer has register $a$ zero.

Use a size parameter $n$ with $k=\Theta(n)$ and bounded check weights and incidences. Thus all matrices in (1) have bounded row and column weights. Register $b$ consists of downward variables $y'_j$ and upward variables $z'_j$ on levels $0\le j\le l$. Each type on level $j$ has at most $C n/\beta^j$ coordinates for some fixed $\beta>1$. Use $l\to\infty$. Take $N$ to represent the equations
$$
 y'_0=Z_0 x,\quad y'_{j+1}=D'_j y'_j,\qquad
 z'_j=L'_j y'_j+R'_j z'_{j+1},\quad z'_{l+1}=0.
 \tag{4}
$$
The right-hand side injection $Z$ in (1) has $Z_0$ at $y'_0$ and is zero elsewhere. Equation (4) gives $N^{-1}Zx$. Let $Y'_j$ and $U'_j$ denote its maps to $y'_j$ and $z'_j$ respectively. For each fixed $j$, $Y'_j$ has bounded row and column weights, uniformly in $n$.

For register $a$ take
$$
 M=\begin{pmatrix}M_y&0\\ L&M_z\end{pmatrix},\qquad
 P=\begin{pmatrix}P_{yy}&P_{yz}\\ P_{zy}&P_{zz}\end{pmatrix},
 \qquad X=\binom{X_y}{0}.
 \tag{5}
$$
Use the same type of geometric upper bound for the $z$ level sizes. All that is needed about $M_z$ is that solving $M_z z=f$ uses upward substitution $z_j=f_j+R_j z_{j+1}$ with $z_{l+1}=0$. In particular, a bounded-weight $f$ supported on levels $0,\dots,J$ has a bounded-weight response for fixed $J$. The dependence of this bound on $J$ is harmless.

## 2. A condition on downward equations

Let $E_j$ insert the $j$th level into the whole $z'$ register. For a fixed $j$ suppose that there exist maps $A_j,B_j,C_j$ with uniformly bounded row and column weights satisfying
$$
 P_{yz}E_j=M_y A_j+P_{yy}B_j+X_y C_j .
 \tag{6}
$$
They take level $z'_j$ to $y,y',x$, respectively. Require that the $y'$ variables in the image of $B_j$ lie within a fixed number of initial levels. All these bounds can depend on $j$. Condition (6) says that injecting a unit into this $z'$ level has a sparse correction in the **downward** equations. There is no restriction on the levels reached by $P_{zz}$ or $P_{zy}$.

**Lemma.** Along any sequence with $Z$ distance tending to infinity and with (6) at a fixed $j$, the number of ones in $U'_j$ is $o(n^2)$.

**Proof.** Given a unit $e$ on level $z'_j$, set
$$
 b=(B_j e,E_j e),\qquad x=C_j e,\qquad
 a=(A_j e, M_z^{-1} T e),\qquad
 T=L A_j+P_{zy}B_j+P_{zz}E_j .
$$
This vector is in $\ker H_X$ by (5) and (6). The row and column weights of $T$ are bounded. For fixed $J$, at most $O(n/\beta^J)$ columns of $T$ meet a row above level $J$ (that is, numbered $>J$), since there are only that many such rows. The constant is independent of $J$. Every other column supplies a bounded-weight vector in $\ker H_X$ with the bound allowed to depend on $J$. For all large enough $n$ it must be a stabilizer. By (2)
$$
 (U'_j)^T e=C_j e+\sum_m (Y'_m)^T (B_j e)_m .
$$
The right side has uniformly bounded weight, because $m$ ranges over a fixed set of initial levels. This bounds the weight of each corresponding row of $U'_j$. The exceptions each cost at most $k$. Consequently the limsup of the number of ones divided by $n^2$ is $O(\beta^{-J})$ for every fixed $J$. Let $J$ tend to infinity. $\square$

## 3. Two consequences

**Theorem.** Either one of the following assumptions rules out simultaneous linear $X$ and $Z$ distance.

1. Condition (6) holds for every fixed $j$.
2. Condition (6) holds at $j=0$ and each fixed upward step on register $b$ obeys $|R'_j u|\ge c_j |u|$ for some $c_j>0$ independent of $n$ and every vector $u$.

In particular the second assumption applies when $X_y$ injects data identically into level zero, $P_{yz}E_0$ lands only in that level, and the upward steps have the stated expansion. No restriction that $P_{zz}=0$ is imposed.

**Proof.** Suppose $Z$ distance tends to infinity. Under the first hypothesis the lemma applies at every fixed level. Under the second it applies first at zero. The identity $R'_j U'_{j+1}=U'_j+L'_jY'_j$ and the weight lower bound, summed over columns, propagate $o(n^2)$ total weight to every fixed $j$. In both cases the $Y'_j$ also have $o(n^2)$ ones for fixed $j$. All levels numbered $>J$ together have at most $O(n^2/\beta^J)$ ones by geometric shrinkage alone. First take $n\to\infty$, then $J\to\infty$. The complete $N^{-1} Z$ has $o(n^2)$ ones. Its $k=\Theta(n)$ columns include one of weight $o(n)$, so (3) gives $X$ distance $o(n)$. $\square$

The only robust-growth assumption in the second case concerns the upward $R'_j$. It is enough that $R'_j$ send every vector of weight at least $\epsilon n$ to weight at least $c_{j,\epsilon} n$ for every fixed $\epsilon>0$. Indeed if a sequence of input matrices has $\Omega(n^2)$ ones in $O(n)$ columns of height $O(n)$, then $\Omega(n)$ columns have weight $\Omega(n)$. This weaker condition still propagates the conclusion by contraposition.

## 4. Alternating cross terms

Here is a class in the first case. Take $X_y,Z_0$ to inject the full level-zero data identically. Let $D_j$ be the downward steps on $a$, and suppose
$$
 T_0=I,\qquad T_{j+1}=D_j T_j (D'_j)^T .
$$
Take $P_{yy}$ with only the blocks $D_j T_j$ from level $j$ to $j+1$, and $P_{yz}$ level diagonal with blocks $T_j K_j$ where $K_j$ has bounded row and column weights for fixed $j$. At $j=0$ choose $C_0=K_0$. At $j\ge1$ choose $B_j$ supported at $j-1$ with block $(D'_{j-1})^T K_j$. Set the other maps in (6) to zero. This verifies (6) exactly. It includes alternating choices $K_j=0,I$. No expansion of $R'_j$ is needed.

For a concrete commuting example let $D,D'$ denote all the strictly downward steps as block shifts with $D D'^T=I+E_0 E_0^T$, where $E_0$ here injects the bottom level into the downward array. Write $U=I+D$, $V=I+D'^T$, and let $J$ be the diagonal projection onto odd levels. With identical level sizes in all four arrays take
$$
 M=\begin{pmatrix}U&0\\ I&V\end{pmatrix},\quad
 N=\begin{pmatrix}V^T&0\\ I&U^T\end{pmatrix},\quad
 P=\begin{pmatrix}D&J\\ J&0\end{pmatrix},\quad
 Q=\begin{pmatrix}I&J\\ I+J&0\end{pmatrix},\quad
 X=Z=\binom{E_0}{0}.
$$
The relation $D J+J D=D$ and its analogue for $D'^T$ give (1) block by block. Here $T_j=I$. This particular model also has a direct short logical when level one is strictly smaller than level zero. The nonzero projector $I+(D'_0)^T D_0$ has bounded column weights, and its image lies in $\ker D_0$. For any nonzero column $x$, the $Z$ logical $(M^{-1}Xx,0,x)$ has only its initial $y,z$ levels occupied, so has bounded weight. The theorem covers the broader setting even without such a sparse projector.

The argument does not rule out cross terms failing (6), other pivot choices or other encoding circuits. In particular, a coupling from $z'_0$ into an inner downward level can evade (6) if it has no sparse lift through the available downward maps.

## 5. Cancellation inside a fixed level

A different obstruction permits $P_{yz}$ to reach an inner level. Assume $X_y$ injects the data at level zero, $M_y$ implements $y_{i+1}=D_i y_i$, and the following holds for a fixed $j$ whose $y$ level has size at most $(1-\epsilon)k$ with fixed $\epsilon>0$. The only nonzero block of $P_{yz}E_j$ is at $y_{j+1}$ and equals $D_j K_j$, with $K_j$ admitting a right inverse $W_j$ of bounded row and column weights. No assumption is needed on $P_{zz}$ beyond the original sparsity. Then the $Z$ distance is bounded.

Indeed for a unit data vector $x$ set $y_0=x$, use the downward recursion through level $j$, then set all deeper $y$ to zero. Set $b_{z'_j}=W_j y_j$ and all other $b$ coordinates to zero. This solves the downward equations including level $j+1$. The map $x\mapsto b$ has rank at most $(1-\epsilon)k$. The residual syndrome in the upward equations, as a matrix on all data units, has bounded row and column weights. By the same geometric counting as in Section 2, at most $O(n/\beta^J)$ of the units need an upward correction touching a level numbered $>J$. Choose $J$ fixed and large enough that the exception count is strictly less than $\epsilon k$. All remaining units have a bounded-weight completion in $\ker H_X$. If all those completions were stabilizers, (2) would give an identity on more than $(1-\epsilon)k$ independent inputs factoring through $x\mapsto b$. This contradicts its rank bound.

## 6. A restriction on the product of the first downward steps

Suppose the data inject identically at level zero on both sides, and $M$ uses the same downward and upward form as in (4), with its own level-diagonal skip blocks $L_j$. For $x\in\ker D_0$, the weight of $(M^{-1}Xx,0,x)$ is at most $C_* |x|$ for a fixed $C_*$, since only $y_0,z_0$ occur. If $x\ne0$ this is a $Z$ logical by (2).

Take $D=D_0$ and $E=D'_0$ with $k$ columns, and suppose $E$ has at most $(1-\epsilon)k$ rows. Write $T=DE^T$. Suppose $T$ is a direct sum of matrices $I+\sigma$ for cycle permutations $\sigma$ with a bounded number of cycles in total. If the columns of $D$ have weight at most $s\ge1$, then the $Z$ distance is $O(k^{1-1/s})$.

To show this, let $m$ be the total number of rows of $D$, at most $C k$. Divide each cycle into intervals of at most $L=\lceil A k^{1-1/s}\rceil$ successive coordinates. Recording the parity on each interval gives a linear map $B$ with at most $m/L+O(1)$ rows. The columns of $BD$ still have weight at most $s$. Thus by choosing a sufficiently large fixed $A$, there are fewer than $\epsilon k$ distinct such columns, for all large $k$. Indeed the number is at most $\sum_{i=0}^s\binom{m/L+O(1)}i$.

The vectors $e_i+e_{i'}$ for which $BD e_i=BD e_{i'}$ span a space of dimension $k$ minus the number of distinct columns, hence greater than $\operatorname{rank} E$. Choose such a pair with $u=e_i+e_{i'}\notin\operatorname{im}E^T$. The syndrome $Du$ has even parity within each interval and weight at most $2s$. Pair its occupied sites within their own intervals. The path between two sites of an interval has those sites as its boundary under $I+\sigma$, at cost at most $L$. Thus $Du=T v$ for some $|v|\le sL$. The word $x=u+E^T v$ is nonzero, belongs to $\ker D$, and has weight $O(L)$ since $E$ has bounded row weight. The initial observation gives the claimed upper bound.

The same proof works for any partition of the syndromes $D e_i$ into fewer than $\epsilon k$ classes for which every within-class difference has a preimage under $T$ of weight at most $L$. It makes no assertion for arbitrary products $DE^T$.

## 7. Finite checks

Run `python3 -B -Werror check_transfer.py` with Python 3.10 or newer and assertions enabled. The [test](check_transfer.py) uses sizes $k=4,8,16,32$ with successive levels halving, $D_j$ adding each consecutive pair and $D'_j$ selecting its first entry. It verifies (1), detects a single perturbed cross term, constructs the completions of the $z'$ unit vectors in Section 4 and checks the explicit logical of weight six. The [saved results](transfer_checks.txt) include both stabilizer and nontrivial completions. These tests illustrate the finite identities. The asymptotic conclusions above rely on the proofs.
