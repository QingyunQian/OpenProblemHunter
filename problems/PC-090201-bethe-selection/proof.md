# A sufficient condition for selection of the largest Bethe value

Research note · Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

This is partial progress on [PC-90201](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90201), from [proposal #2129 by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2129) concerning [Huang and Vontobel, Conjecture 28](https://arxiv.org/abs/2506.16250v3). We use the statement, Bell matching convention and normalization of that proposal. The global assertion for arbitrary positive definite inputs stays open. The arguments below give local criteria, a fractional allocation theorem and a perturbation of the proposers' seven-edge example with a nonuniform maximizing fixed point.

## Inputs from the proposal

Write $Z_n$ for the average of the partition function of the degree-$n$ random cover. For a normalized BP fixed point let $Z_v,Z_e$ be its vertex and edge contractions and $b=\prod_vZ_v/\prod_e Z_e$. All messages are positive definite by positivity of every vertex operator $G_v$.

We use Zhang and Cui's [switching identity](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/920d3306f85b144e5de16c6e74e7ae8fc963598f/lift/switch.md) and [upper bound](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/920d3306f85b144e5de16c6e74e7ae8fc963598f/lift/upper.md), which give $\limsup Z_n^{1/n}\le\max b$. To recall the argument, condition one matched pair by sandwiching with its Bell operator. The coefficient is $1+(D_e^2-1)/n$ by counting the one matched and $n-1$ unmatched preimages. The normalized environments on any fixed number of marked registers have subsequential product-mixture limits by separate exchangeability after conjugation with $G_v^{1/2}$. Inverting these conjugations gives positive factors $R_v$ normalized by $\operatorname{Tr}G_v R_v=1$. Applying the conditioning identity with extra marks, then closing one partner, gives almost surely the single-leg fixed-vector identity (4) of the cited upper bound. The map sends every nonzero positive input with nonzero output to a definite output because $G_u$ is definite at the opposite vertex. Its positive fixed vectors therefore span at most a ray by subtraction up to the positivity boundary. Testing the other legs forces product form and the BP equations. Forcing all edges of one layer and deleting that layer identifies every subsequential limit of $Z_{n-1}/Z_n$ with an average of $1/b$. Taking geometric means gives the stated upper bound.

For the other direction use their [projection inequality](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/920d3306f85b144e5de16c6e74e7ae8fc963598f/lift/lower.md). Filter $G_v$ with the tensor product of incoming message square roots on both sides and divide by $Z_v$ to obtain $\rho_v$. Choose the Schmidt bases of each filtered bond so both reduced states are the same positive diagonal trace-one matrix $\sigma_e$. For each edge $e=uv$, choose numbers $a_{ue},a_{ve}\ge0$ with sum one. Define

$$
S_v=\bigotimes_{e\ni v}\sigma_e^{-a_{ve}/2},\qquad
f_v(U)=\operatorname{Tr}\rho_v S_v W_v S_v^{-1},\qquad
W_v=\bigotimes_{e\ni v} W_{ve},
$$

where $W_{ue}=U_e$ and $W_{ve}=\overline U_e$ in a fixed orientation. Then
$$
 Z_n/b^n\ge \left|\int\left(\prod_v f_v(U)\right)^n\,dU\right|^2. \tag{1}
$$
Integration is over independent Haar unitaries. The split of each exponent is free. On a vectorized permutation of the $n$ copies the two end actions of the same real diagonal tensor power agree. This holds for inverse filters as well. Thus both the filtered bond and the compression of the squared inverse filter to the permutation span are unchanged, exactly the quantities needed in the cited projection inequality.

## Two local tests

It suffices to meet **one** of the following tests at each vertex at a maximizing fixed point, with a single consistent choice of edge splits. Vertices may use different tests.

1. Let $J$ include all incident legs carrying a nonscalar filter. The joint marginal on $J$ is $\tau$. Write $S$ for the filter restricted to $J$ and ignore scalar factors. Suppose $S$ commutes with $\tau$ and, in some simultaneous eigenbasis, the two lists of diagonal entries of $\tau S^2$ and $\tau S^{-2}$ admit the same nonincreasing order. The empty $J$ is allowed.
2. Write $D_v=\prod_{e\ni v}D_e$, $C_v=2\sum_{e<j}\sqrt{D_eD_j}$ over incident pairs and $\delta_v=D_v\lambda_{\min}(\rho_v)$. Require
$$
 C_v\|S_v^{-1}\rho_v S_v-\rho_v\|_1<\delta_v . \tag{2}
$$
One may replace the trace norm in (2) by $\kappa(S_v)-1$, with $\kappa$ the spectral condition number. Indeed normalize the smallest eigenvalue to one and subtract the spectral midpoint from $S_v$ in the commutator $S_v^{-1}[\rho_v,S_v]$. The trace ideal bound gives the assertion.

Here is the common conclusion. With $u_e=|\operatorname{Tr}U_e|/D_e$, there is an $\epsilon_v>0$ such that
$$
 |f_v|\le1-\epsilon_v\left(1-\prod_{e\ni v}u_e\right). \tag{3}
$$

**First test.** For any state with marginal $\tau$, purify it and take the Schmidt expansion across $J$ versus its complement including the auxiliary system. The expectation has the form
$$
 \operatorname{Tr}\big(\sqrt\tau S W_J S^{-1}\sqrt\tau\,K\big)
$$
with $K$ a contraction, the transpose of a compression of the remaining unitary. It is bounded by the trace norm of the matrix before $K$. The variational characterization of that norm and the singular-value trace inequality bound it by the sum of the ordered singular-value products of $\sqrt\tau S$ and $S^{-1}\sqrt\tau$. By the common ordering this sum is $\operatorname{Tr}\tau=1$. This bound holds for every state with this same marginal, including a residual state obtained by subtracting a small multiple of $\tau\otimes I_{J^c}/D_{J^c}$ and renormalizing. Subtraction is possible by full rank. For the subtracted state the filters cancel in the trace, and the state is itself bounded below by a positive multiple of $I/D_v$. Its expectation is therefore bounded by a strict convex combination of $\prod u_e$ and one. This proves (3).

**Second test.** Use scalar phases to arrange that each normalized trace is $u_e$. The difference $L=S_v^{-1}\rho_v S_v-\rho_v$ has zero trace and all single-leg reductions zero, since each $\sigma_e$ commutes with its own filter. Expand $\bigotimes W_{ve}$ around $u_e I$ and group the terms with at least two deviations by the positions of the first two deviations. The factors afterwards recombine into unitaries. Each pair of deviations has operator norm at most
$$
 \sqrt{D_eD_j}\sqrt{(1-u_e^2)(1-u_j^2)}
 \le 2\sqrt{D_eD_j}\left(1-\prod u_i\right)
$$
by the Frobenius bound. The zero- and one-deviation terms vanish against $L$. The unfiltered state dominates $\delta_v I/D_v$, so its expectation has modulus at most $1-\delta_v(1-\prod u_i)$. Adding the bound for $L$ gives (3) with $\epsilon_v=\delta_v-C_v\|L\|_1$.

**From (3) to selection.** On the product of projective unitary groups, the identity is the unique point of modulus one. The first derivative of $\prod_v f_v$ vanishes there since the two marginal expectations cancel edge by edge, with the conjugate representation on the second leg. On traceless Hermitian exponential coordinates $H_e$ we have $u_e=1-\operatorname{Tr}H_e^2/(2D_e)+O(\|H_e\|^3)$. Hence the negative real part of the Hessian of the logarithm is positive definite by (3). Outside a small chart the contribution decays exponentially. Inside, scaling coordinates by $n^{-1/2}$ gives Gaussian domination and a nonzero limiting integral after multiplying by $n^{\sum_e(D_e^2-1)/2}$. Indeed, whiten the strictly positive real quadratic part and orthogonally diagonalize the imaginary part. Each one-dimensional Gaussian integral is nonzero. In (1) this proves
$$
 Z_n\ \ge\ c\,b^n n^{-\sum_e(D_e^2-1)}
$$
for all sufficiently large $n$ with a constant $c>0$. Together with the upper bound this proves ordinary convergence to the maximum under the stated tests.

## Graph consequence

Assign each nonuniform edge to one endpoint, placing its entire exponent there. If the joint marginal on the assigned legs at every vertex is the product of the individual marginals, the first test holds since $\tau S^2=I$. This always works if each connected component of the nonuniform-edge subgraph has at most one cycle, counting a pair of parallel edges as a cycle. Orient the cycle cyclically and all trees away from it, or away from a root in a tree component. Each vertex receives at most one edge. **Uniform edges can have any incidence structure.** Even for many nonuniform cycles the product-marginal condition can still apply.

For the [four-edge star obstruction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/920d3306f85b144e5de16c6e74e7ae8fc963598f/lift/obstruction.md), assign one edge to the center and the other three to the leaves. For the unitary tuple given there, the center ratios are $64,1,1,1$. The value is
$$
 (1+(32/4097)(64+1/64))/16=3/32.
$$
The proof of (3) works for every unitary tuple. The star itself already has a unique fixed point and serves only to check the change of filters.

## A noncommuting seven-edge example with five fixed points

Modify [Zhang and Cui's example](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/920d3306f85b144e5de16c6e74e7ae8fc963598f/lift/example.md) on two vertices joined by seven binary edges. At both vertices use identity except for the principal block on $0^7,1^7$, where the entries are
$$
 \begin{pmatrix}1+c&2i\\-2i&1+a\end{pmatrix},\qquad
 c=4096/363,\qquad a=c+10^{-6}.
$$
The full operator lies between $I$ and $15 I$ by the row sum bounds. Partial transposition on one leg moves the coherence to a block with diagonal entries one and eigenvalues $1\pm2$. Thus the example retains nonclassical local operators.

As in the original example the maximal off-diagonal message magnitude $r$ is at most $1/2$ and at most $r^6$, by the off-diagonal contraction and output trace at least two. Therefore all messages are diagonal. If two edge probabilities at one end differ, the log-odds distance between the corresponding outputs strictly contracts. Indeed, with the other five inputs fixed the output odds as a function of the other leg's odds $t$ are
$$
 \frac{1+(1+aA)t}{1+cB+t}
$$
where $A$ and $B$ are the all-one and all-zero products for the five remaining inputs. The derivative in log-odds coordinates is the difference of two numbers strictly between zero and one. Applying this observation at both ends forces equal probabilities among the edges. The resulting update $(1+ap^6)/(2+ap^6+c(1-p)^6)$ is strictly increasing, so there is no nonconstant two-cycle. A common probability $p=(1+x)/2$ solves
$$
 H(x)=x+cp(1-p)^6-a(1-p)p^6=0,
 \qquad b(x)=\frac{(1+ap^7+c(1-p)^7)^2}{((1+x^2)/2)^7}.
$$

In positive odds $t=p/(1-p)$ the equation is $(t-1)(1+t)^6+ct-at^6=0$ with five sign variations. The [rational check](check.py) brackets five distinct roots by opposite signs on $(-1,-0.51)$, $(-0.51,-0.45)$, $(0,10^{-5})$, $(0.45,0.51)$ and $(0.51,1)$. Descartes' rule of signs excludes all others. By interval evaluation after 44 bisections, the central root gives $177.113<b<177.114$, and the other four values are below $168.703$. This is the unique maximizing assignment.

Every edge now has marginal proportional to $\operatorname{diag}((1-p)^2,p^2)$, so none is uniform. Split every exponent equally. The nonzero coherence joins distinct eigenvalues of the split filter, so the filter does not commute with the state. Nevertheless, with $h=10^{-5}$,
$$
 C_v=84,\qquad
 \kappa(S_v)=\left(\frac{1+x}{1-x}\right)^{7/2}
 \le\left(\frac{1+h}{1-h}\right)^4,\qquad
 \delta_v\ge (1-h)^7/15.
$$
The last inequality uses the lower operator bound $G_v\succeq I$ and $Z_v\le15$. The cost in (2) is below $0.007$ and $\delta_v>0.06$. This proves selection of the largest of the five values here. The norm test covers an open neighborhood of the local filtered data, and places no restriction on the topology of the nonuniform-edge subgraph.

Run the standard-library verification from this directory with

~~~sh
python3 -IS check.py
~~~

[Recorded output](output.txt) checks the finite rational comparisons. The asymptotic argument requires mathematical review. The local tests are sufficient and do not imply that all positive definite instances satisfy them.

### Provenance

The projection inequality, asymptotic integration criterion, upper bound, original star and original symmetric seven-edge example are from the linked proposal materials by Zhang and Cui. The local tests, their graph consequence, the biased version of the example and rational checks are the additional contributions here. OpenAI GPT-6 in Codex assisted with analysis, construction, verification and writing.
