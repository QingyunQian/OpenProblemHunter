# Coherent branch-and-bound with ambiguous relaxation answers

## Composition theorem

Use a fixed branching tree of maximum degree (children) $b$ and depth $d\ge1$, with feasible optimum $v$. Assume the following.

* Paths describe nodes reversibly. Leaves have exact feasibility, value and witness routines, including any residual continuous problem. Finite feasible values lie on a known ordered grid with $2^w$ entries, indexed in $w$ bits. One can instead use a certified polynomial-bit separation and final exact reconstruction. Infeasible leaves are never marked.
* At each internal node $u$, the ideal relaxation value $L_u$ lower bounds every descendant feasible value. A reversible solver from clean scratch returns a numerical answer within $\epsilon$ of $L_u$ with probability at least $2/3$. Its coherent circuit, controlled version and inverse are available, with private fresh workspace per call along a path. Include addressing, input building and workspace operations in time $T_q(\epsilon)$ or a polynomial overhead. A certified one-sided solver can instead directly return $[L_u-\eta,L_u]$ on success.
* Let $Q_\eta$ count the root and every node for which **all strict ancestors** have $L_u\le v+\eta$, with $\eta=2\epsilon$ for two-sided answers. A known upper bound $Q$ on $Q_\eta$ is supplied for a fixed-budget theorem. This may be a structural bound. The optimum itself is not supplied. Take $b,w$ polynomially bounded in the depth or include their dependence below.

There is an exact optimum search with success at least $1-\delta$ and cost
\[
 O\!\left((w+bd+1)\log\frac{2(w+bd+1)}{\delta}\,
 \sqrt{1+db(Q+1)}\right)
\]
walk steps, each costing $O(d\log(2b)+1)$ basic solver calls plus reversible tree, leaf and register handling. This is of the requested form with a polynomial depth factor under the cost assumptions. No promise separates intermediate values from the pruning threshold. In particular a coherent solver need not round to a unique answer even after amplification.

## Decision at threshold $z$

Shift a two-sided estimate down by $\epsilon$ and take independent coherent medians to get a lower estimate in $[L_u-\eta,L_u]$ except with probability $\rho\le 1/(16d\,M)$, where $M$ bounds the entire tree size, e.g. $(b+1)^{d+1}$. This costs $O(\log(dM))$ repetitions by a binomial tail. Measurements and random bits are purified. A pass means the estimate is at most $z$. Let $p_u$ be its probability. Along any path to a leaf of cost at most $z$, $p_u\ge1-\rho$. If $L_u>z+\eta$, $p_u\le\rho$. Intermediate probabilities are unrestricted.

The following walk is a weighted backtracking walk in the spirit of [Montanaro](https://arxiv.org/abs/1509.02374) and [Belovs](https://arxiv.org/abs/1302.3143). Include an incoming root edge $r$. For every node and every history of the preceding solver work registers, its incoming edge is a basis state. From an internal node each child slot $j$ has a register storing the entire output of the local coherent solver, including garbage. A passing string leads to the real child with that string appended to its history. A failing string leads to a separate dummy terminal. Missing child slots may always lead to a dummy. There are precisely $b$ slots per internal node. This enlarged tree need never be enumerated.

For one such node-history copy define its star vector
\[
 s_u=|\mathrm{in}\rangle+
 c_u\sum_{j=1}^b\sum_y A_u(y)|j,y\rangle,\qquad
 c_{\rm root}=\sqrt{4d},\quad c_u=1\text{ elsewhere},
\]
where $A_u(y)$ is the solver amplitude. At unmarked terminals use only the incoming edge. At marked leaves omit the star altogether. Histories stay attached to outgoing edges. Even-depth stars are mutually orthogonal, as are odd-depth stars. Denote their span projectors by $P,R$ respectively and use $W=(I-2R)(I-2P)$. In particular $Rr=0$.

Each star has known squared norm $1+bc_u^2$ at an internal node. This is why failed calls have individual dummy endpoints. In a fixed parity block decode the parent history from the path and depth, prepare the normalized star by a scalar rotation, uniform child choice and a controlled solver, and use preparation, a phase flip and inverse preparation for the reflection. On an outgoing edge whose scratch is arbitrary the inverse acts on that scratch, without requiring that the input was a successful estimate. A terminal reflection uses the stored pass bit and exact leaf test. Variable-length stacks can be padded and addressed by controlled swaps in polynomial depth overhead. The construction retains path workspace, so it never requires copying or deterministically identifying a quantum answer. Approximate gate synthesis, if needed, can have operator error $o(1)$ divided by the total operation count by telescoping. This adds the usual logarithmic precision overhead in a standard gate model.

Prepare a uniform time register $t=0,\ldots,K-1$, apply controlled $W^t$ to $r$ and project time back onto its uniform state. The acceptance probability is $\|K^{-1}\sum_tW^t r\|^2$. The controlled powers cost $O(K)$ steps.

### Yes case, even far above the optimum

Choose one successful original path. Use root coefficient one. Recursively, for incoming coefficient $a$ at a history, assign edge amplitudes $-aA_u(y)/(c_u p_u)$ on the chosen child slot for passing $y$ only. All other outgoing coefficients are zero. This vector is orthogonal to every star since the squared passing norm is $p_u$. At depth $j\ge1$ its squared mass is at most $(4d)^{-1}(1-\rho)^{-j}$. Thus its squared norm is below $1+1/2$, and after normalization its squared overlap with $r$ exceeds $2/3$. It is fixed by $W$. A marked root is immediate. Hence the test accepts with probability at least $2/3$ for **every** $K$.

### No case, including false passes

There are no marked leaves. Express $r$ as a sum of stars, starting with root coefficient one and giving each child the negative of its incoming coefficient contributed by its parent. This cancels every nonroot edge. Let $a$ be the even part and $a'$ the odd part, so $r=a+a'$, $Pa=a$ and $Ra'=a'$. Since $Rr=0$,
\[
 (I-W)a=2(I-R)a=2r.
\]
The average therefore has norm at most $\|a\|/K$ by telescoping.

At a real nonroot node the total squared coefficient over histories is $4d$ times the product of the pass probabilities of its strict ancestors. Since $z<v$, the sum of those products including the root is at most $Q_\eta+M\rho$. Indeed any node outside the counted tree has at least one ancestor with $L_u>v+\eta$. Across all stars the sum of squared star contributions is one plus twice the mass sent to all child edges, including failures, by orthogonality of incident basis elements and the cancellation recursion. Thus
\[
 \|a\|^2\le 1+8db(Q_\eta+M\rho).
\]
Choosing $K$ at least four times the square root of this upper bound with $Q_\eta+M\rho$ replaced by $Q+1$ gives no-case probability at most $1/16$.

## Optimization and the classical comparison

Repeat each decision independently and use majority. Binary search the grid, then at the optimal threshold descend by decisions on child subtrees. During descent the root of the current subtree has a path to an optimal leaf on the successful event so far. Its ancestors all have $L_u\le v$, so every subtree count at threshold $v$ used for a no answer is bounded by the same $Q_\eta$. The preceding no proof uses only $z\le v$ and absence of a marked leaf in the tested subtree. A union bound conditional on previous correct answers proves the claimed success probability. No oversized positive-threshold tree is charged to $Q$.

For an exact classical traversal expanding ties at the optimum, use $Q_0$ as a reference. The degradation is the factor $\sqrt{Q/Q_0}$ over a square-root traversal of that reference. More generally compare the displayed total cost, including reversible overheads, with the actual $Q_{\rm cl}T_c$. A speedup needs $\sqrt Q$ times the quantum per-step and polynomial factors to be smaller. A sufficient stability condition is that no ideal bound lies in $(v,v+\eta]$. Then $Q_\eta=Q_0$. Another is an independently established small bound on the sum of subtree sizes beneath first newly expanded nodes. No equality to the size of an arbitrary incumbent-dependent heuristic is presumed.

The difference can be exponential even with linear relaxations. Let $x$ and $d-1$ dummy variables be binary, branch on $x$ first, and minimize $\Delta x$ with $0<\Delta<\eta$. Require each dummy $y$ to obey $0\le y\le x$. At $x=0$ all dummies are fixed. At $x=1$ the whole dummy cube remains. With a zero incumbent the exact strict-worse prune kills the latter immediately. The shifted bound may expand the entire cube. This illustrates the need to account for the enlarged tree in this oracle model, not a lower bound on algorithms exploiting the formula of this particular instance.
