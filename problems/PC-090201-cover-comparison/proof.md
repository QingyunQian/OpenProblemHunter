# A finite-cover comparison for positive definite tensor networks

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

Partial result for [PC-90201](https://github.com/OpenRSI-Foundation/physics-commons/issues/2129), the positive definite version of [Huang and Vontobel, Conjecture 28, (15)](https://arxiv.org/pdf/2506.16250v3). The question and its earlier partial results were submitted by Xinglang Zhang and Zhiqing Cui. The [previous filter tests](https://github.com/OpenRSI-Foundation/physics-commons/issues/2232) and the present theorem use different hypotheses. Here we estimate the partition functions themselves, with both signs of interference allowed.

## 1. Statement

Use a fixed finite loopless graph with labeled edges, possibly parallel, and paired bases of finite size $D_e$ on each edge. At each vertex $v$ let $G_v$ be Hermitian positive definite on the product of the incident spaces. For each edge match its two sets of $n$ copies by an independent uniform permutation. Use the unnormalized Bell vector $\sum_a |a,a\rangle$ on each matched pair and the same matchings on ket and bra. Thus the averaged contraction is
$$
 Z_n=\mathbb E_\pi\sum_{x,y}\prod_{i}G_{v(i)}[x_i,y_i],
$$
where $i$ runs over lifted vertices, $v(i)$ denotes its base vertex, and $x,y$ are assignments of one symbol per lifted edge, with local strings $x_i,y_i$. Write $D_n^{\rm cl}$ for this average restricted to $x=y$, using the strictly positive diagonal tables $g_v(a)=G_v[a,a]$.

**Local hypothesis.** In these paired bases, each $G_v$ is a finite sum of matrices $H_{v,j}$ supported on $S_{v,j}\times S_{v,j}$ and positive definite on their respective nonempty sets of strings $S_{v,j}$. The sets may overlap. Singletons are allowed. On each nonsingleton set, every coordinate is either constant or injective, and at least $k\ge2$ coordinates are injective. Call the latter coordinates active. For example, one can use two-string blocks on any pairs of strings at Hamming distance at least $k$. Strictly diagonally dominant matrices with off-diagonals only at such distances always qualify. Indeed allocate to each nonzero pair equal diagonal amounts slightly larger than the modulus of the entry, leaving positive singleton remainders. A single larger block may also have arbitrarily strong correlations subject to strict positivity on its support.

**Theorem.** Under this hypothesis there are constants depending only on the fixed data and decomposition such that for every $n\ge1$
$$
 0<c\ \le\ Z_n/D_n^{\rm cl}\ \le C<\infty.
 \tag{1}
$$
If $k\ge3$ then
$$
 \left|Z_n/D_n^{\rm cl}-1\right|=O(n^{2-k}).
 \tag{2}
$$
This exponent is sharp for each $k\ge3$. All matrix BP fixed points are diagonal and correspond exactly to the classical BP fixed points. In particular
$$
 \lim_{n\to\infty}Z_n^{1/n}=\max_{m\ {\rm BP\ fixed}}b(m)
 \tag{3}
$$
with the Bethe quotient of PC-90201, including when the fixed points have different values. There is no smallness assumption on the coherences relative to a loop expansion. General positive definite tensors without the decomposition remain open.

## 2. Grouping the interference terms

Normalize each $H$ on its support by dividing entry $(a,b)$ by $\sqrt{H[a,a]H[b,b]}$. Denote the resulting correlation matrix by $R_H$. Let $\delta>0$ be the minimum of their smallest eigenvalues. Take $0<r<1$ bounding the moduli of all their off-diagonal entries, possible by the positive two-by-two minors. Let $M$ be the maximum support size. The all-singleton case is immediate.

Fix a cover and expand the local sums, choosing one label $j_i$ at each lifted vertex, the same for the two strings in the matrix entry. Hold this list fixed. Restrict to assignments with each $x_i$ in its designated support. Empty lists of feasible assignments contribute zero. A leg in a singleton support is inactive.

Join vertices along matched edges active at both ends. Include as vertices only the copies with a nonsingleton label. Call a connected component **closed** if every active leg in it is paired to an active leg. Along a doubly active edge either endpoint's local string determines the other's, because the symbol on that edge is injective on each support. Thus on a component with an active leg facing an inactive one, the constant symbol fixes the entire component. On each closed component the feasible choices are determined by a single root string. There are at most $M$ choices, and any two distinct choices have distinct strings at every vertex in that component. Constraints on inactive legs are constant. It follows that the feasible assignments are the Cartesian product of these choices and the fixed part.

On a closed component $C$ of size $s$, let $h_a$ be the square root of the product of the diagonal weights for its choice $a$. Its exact contribution divided by its diagonal contribution is
$$
 q_C=\frac{h^*R_C h}{h^*h},\qquad
 R_C=\mathop{\circ}_{i\in C} R_{H_i}[\text{choices at }i],
$$
where the factors are principal submatrices in the common choice order and $\circ$ means entrywise product. Indeed the denominator sums over a single choice and the numerator independently sums over the two choices on ket and bra. The Schur product theorem gives $R_C\succeq\delta I$ by subtracting $\delta I$ from one factor, since the others have diagonal one. Each off-diagonal has modulus at most $r^s$. Therefore
$$
 q_C\ge\delta,\qquad |q_C-1|\le (M-1)r^s,\qquad
 |\log q_C|\le a r^s,\quad a=(M-1)/\delta.
 \tag{4}
$$
The estimate follows from the row sum bound and $\delta\le1$. All other pieces have ratio one.

Use the probability measure on triples $(\pi,x,j)$ proportional to the uniform cover weight times $\prod_i H_{v(i),j_i}[x_i,x_i]$. Its normalizer is $D_n^{\rm cl}$. By the factorization just proved,
$$
 Z_n/D_n^{\rm cl}=\mathbb E\prod_{C\ {\rm closed}} q_C.               \tag{5}
$$
In particular no termwise positivity of the off-diagonal expansion has been assumed.

## 3. Uniform control even for rare symbols

Condition on the local strings at the labeled copies and the chosen labels, leaving the matchings random. Each type $t=(e,b)$ consists of the ports of base edge $e$ carrying symbol $b$, with equal counts $m_t$ on its two sides. The conditional law is independent uniform bijections within types, since the diagonal weight is now constant. Write $T=\sum_e D_e$ for the number of possible types. The argument also works on any residual set of copies with equal port counts on both sides of each type.

Let $N_s$ count closed components of size $s$. Each such component has minimum active degree two. Pick a root incident to a type of smallest count $m$ among its active ports. There are at most $2m_t$ candidate roots for each possible minimizing type $t$. Starting at a candidate, follow a single walk, choosing the first active port at the start and then the first active port different from the arrival port in a fixed order. Stop on meeting an inactive opposite port, encountering a type with count below $m_t$, or revisiting a vertex. For a component with this minimizing type, a revisit must occur within $s$ steps.

Until the first revisit every new query uses an unexposed port. When $m_t\ge 2s$, the opposite side has at least $m_t-s$ available ports of the queried type, and at most $s$ of these can belong to previously seen vertices, since each base edge has only one port at each incident vertex. The chance of a revisit by step $s$ is at most $2s^2/m_t$. For $0<m_t<2s$ this bound is already at least one. Hence, conditionally and uniformly,
$$
 \mathbb E N_s\le 4Ts^2,\qquad
 \mathbb E W\le B:=4T\sum_{s\ge2}s^2r^s<\infty,\quad W=\sum_C r^{|C|}.
 \tag{6}
$$
If there are no edges all claims are immediate.

For clarity, let $F_\ell$ sum $\prod_{i=1}^\ell r^{|C_i|}$ over ordered lists of distinct closed components. Specifying a first component by its vertex set and all its internal active pairs imposes exactly those pairings. Every active port of the component is used, so no external restriction is needed. Its inactive ports can be kept as inactive boundary ports in the residual bijections. Their symbols and types stay fixed. Equivalently retain its vertices with zero remaining active ports. The rest of each matching is uniform and independent across types. Thus (6) still applies. Induction gives $\mathbb E F_\ell\le B^{\ell-1}\mathbb E W$ for $\ell\ge1$ under any such conditioning. This step does not require independence of the component counts.

Set $b_0=M-1$. From (4) and the product expansion,
$$
 \mathbb E\left|\prod_C q_C-1\right|
 \le\mathbb E\left[\prod_C(1+b_0r^{|C|})-1\right]
 \le b_0 e^{b_0B}\mathbb E W.                                      \tag{7}
$$
Also $\mathbb E\prod_C q_C\ge\mathbb E e^{-aW}\ge e^{-aB}$. This proves (1) after removing the conditioning.

## 4. Faster decay when at least three legs change

Under the diagonal law, summing over the labels first leaves the original positive tables $g_v$. For any fixed matching, condition a single lifted edge on every other edge symbol. Every symbol has conditional probability at least a fixed $\eta>0$, uniformly in the cover, since only two strictly positive tables enter. For example take the minimum over $e=uv$ of
$$
 \frac{\min g_u\min g_v}{D_e\max g_u\max g_v}.
$$
The same lower bound holds under partial conditioning by averaging. For each type, expose the $n$ corresponding edge symbols successively. Iterated conditioning gives $\mathbb E e^{-m_t}\le(1-\eta(1-e^{-1}))^n$, so the probability that any $m_t<\eta n/2$ is exponentially small by Markov's inequality and a union bound. This is uniform in the matching and hence valid after mixing.

Return to the conditioning in Section 3, with all counts at least $\eta n/2$. Let $\Delta$ be the maximum degree. For a given root, explore the whole active component, querying each still unpaired active port in a fixed order. Abort at any inactive partner or if more than $s$ vertices are discovered. To find a closed component of size $s$ requires at most $\Delta s$ queries, and at least
$$
 ks/2-(s-1)=1+(k-2)s/2\ \ge\ k-1
$$
queries that join two discovered vertices, since $s\ge2$ by looplessness. For $\Delta s\le\eta n/4$ the conditional probability of such a join at any query is at most $4s/(\eta n)$. Bounding the probability of any specified $k-1$ such query times by successive conditioning gives
$$
 \mathbb E N_s\le n|V|\binom{\Delta s}{k-1}
                   \left(\frac{4s}{\eta n}\right)^{k-1}.
$$
Sum against $r^s$. The omitted large sizes contribute exponentially little even using $N_s\le n|V|$. On exceptional count profiles use (6). Thus $\mathbb E W=O(n^{2-k})$, and (7) proves (2).

**Sharpness.** Take two vertices with $k$ parallel binary edges. At each use identity with real off-diagonals $h\in(0,1)$ between $0^k$ and $1^k$. Here $D_n^{\rm cl}=2^{kn}$. Any given pair of opposite copies forms an isolated component with probability $n^{-k}$. Terms changing just this component contribute $2h^2/2^k$ relative to the diagonal sum for that matching. They are distinct across pairs, and all other terms are nonnegative. The excess ratio is at least $2^{1-k}h^2n^{2-k}$. This also shows why one cannot demand convergence of the ratio to one at $k=2$.

## 5. Why matrix BP reduces to scalar BP

For each directed incidence use a trace-one incoming message. The output $C$ at a vertex before transposition contracts the local matrix against all its other incoming messages using trace pairing. The neighboring input is $C^{\mathsf T}/\operatorname{Tr}C$. Every fixed point has positive definite messages by the lower spectral bounds on the local matrices. Define
$$
 u=\max_{m,\ a\ne b}\frac{|m[a,b]|}{\sqrt{m[a,a]m[b,b]}}\le1
$$
over these messages, with an empty maximum taken as zero. For a block active on the output coordinate, each output symbol specifies at most one string. Its diagonal contribution at $a$ is the corresponding block diagonal entry times the product of the other incoming diagonal entries, or zero for an absent symbol. The off-diagonal contribution between $a$ and $b$ has modulus at most $ru^{k-1}$ times the geometric mean of those two diagonal contributions. This uses at least $k-1$ other differing coordinates. A block constant at the output contributes only to a single diagonal entry, nonnegatively by positivity of the contraction, including if the other inputs have coherences.

Sum the bounds by Cauchy–Schwarz over labels. Transpose and normalization preserve the ratios, so $u\le ru^{k-1}$ forces $u=0$. With diagonal inputs the output is diagonal, because no supported pair differs on exactly one coordinate. Its diagonal is the scalar update for $g_v$. Therefore the correspondence is exact in both directions, preserving all vertex and edge factors.

## 6. Scalar limit and selection

Here is the classical type argument in the conventions used above, included to make (3) independent of any conjectural input. For incoming probability vectors $m_{v,e}$ define
$$
 Z_v=\sum_x g_v(x)\prod_{e\ni v}m_{v,e}(x_e),\qquad
 Z_e=\sum_a m_{u,e}(a)m_{v,e}(a),\qquad b(m)=\prod_v Z_v/\prod_e Z_e.
$$
Take probability distributions $p_v$ on local strings and $p_e$ on edge symbols, imposing that both incidence marginals equal $p_e$. On this compact polytope put
$$
 \Phi(p)=\sum_v[H(p_v)+\langle p_v,\log g_v\rangle]-\sum_e H(p_e)
$$
with natural logarithms. For types of denominator $n$, the contribution to $D_n^{\rm cl}$ is
$$
 \prod_v\left[\binom n{np_v}\prod_x g_v(x)^{np_v(x)}\right]
 \prod_e\binom n{np_e}^{-1}.
$$
Indeed after assigning strings to copies, uniform bijections match symbols with the displayed reciprocal probabilities. The type count is polynomial and the log of each term is $n\Phi+O(\log(n+1))$ uniformly by factorial estimates. Rational feasible points are dense by rationality of the polytope. For a fixed rational approximation of denominator $q$, take $\lfloor n/q\rfloor$ batches of its counts and fill any leftover with copies of one deterministic global assignment. Thus $\lim_n n^{-1}\log D_n^{\rm cl}=\max\Phi$.

A maximizer is interior relative to the normalization and consistency equalities. If a symbol on an edge is missing, independently at each of the two incidence laws replace that coordinate by the missing symbol with probability $\epsilon$, updating the shared edge marginal accordingly. Each endpoint entropy gains $\epsilon\log(1/\epsilon)+O(\epsilon)$ while the subtracted edge entropy costs this amount once. The bounded energy term changes by $O(\epsilon)$. Once every edge symbol has positive mass, filling a missing vertex string by mixing its law slightly with the product of incident marginals also strictly increases the objective.

At an interior maximum introduce multipliers $\log m_{v,e}(a)$ for the equations “vertex marginal minus edge marginal equals zero.” Differentiating in the vertex and edge laws, with normalization multipliers, gives
$$
 p_v(x)=g_v(x)\prod_{e\ni v}m_{v,e}(x_e)/Z_v,\qquad
 p_e(a)=m_{u,e}(a)m_{v,e}(a)/Z_e.
$$
Positive message scales cancel. Consistency after cancellation of one message is exactly scalar BP. Conversely any BP point gives such consistent laws. Substitution cancels all the log-message terms and gives $\Phi=\log b(m)$. Hence $\max\Phi=\log\max b$. Together with (1) and Section 5 this proves (3).

An [explicit example](example.md) separates this theorem from both sufficient tests in #2232. The rates compare two averages. They need not hold for a specified deterministic matching.

## 7. A closure extension for the limit

When $k\ge3$, conclusion (3) also holds for **positive semidefinite summands**, retaining positive definiteness of each total $G_v$. Indeed the BP argument now gives $u\le u^{k-1}$ by the nonnegative two-by-two minors. We have $u<1$ since each fixed-point message is positive definite and there are only finitely many entries. Thus the same diagonal BP correspondence holds.

For each vertex add $\epsilon I$ on the support of every summand and sum, obtaining $G_v(\epsilon)$. For a common finite $L$ the inequalities $G_v\preceq G_v(\epsilon)\preceq(1+L\epsilon)G_v$ follow from strict positivity of the totals. By tensoring and contraction against the positive Bell operators, the logs of the $n$th roots change by at most $|V|\log(1+L\epsilon)$, uniformly in $n$. The same holds on the diagonal side. Apply (1) to the perturbed problem first at fixed $\epsilon$, then send $\epsilon$ to zero. This proves the equality of the two exponential growth rates. The argument does not give (1) or (2) for singular blocks.
