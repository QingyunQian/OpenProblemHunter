# A state-only series for single-copy POVM steering

Qingyun Qian · PC-12418

## Answer

I take the **explicit necessary and sufficient analytical characterization** option. For input dimensions $a,b$, the rule below generates rational functions $A_j$ of the real and imaginary entries of $\rho_{AB}$ with strictly positive denominators, using addition, multiplication, division and constant coefficients of finite Laurent polynomials. Put $n=a^2$, $D=n^2+nb^2$, $E=b^2$ and

$$
r_j(k)=(1+2jk)2^{-j}+4k\,4^{-j}.
$$

Then

$$
\boxed{\rho\text{ is unsteerable from A to B}\quad\Longleftrightarrow\quad
A_j(\rho)\le r_j(E)\quad\text{for every integer }j\ge1.} \tag{1}
$$

Equivalently, one nonnegative scalar
$G=A_1+\sum_{j\ge1}(A_{j+1}-A_j)$ vanishes. This series is absolutely and uniformly convergent with explicit truncation error given below. Any strict violation in (1) constructs an actual finite steering witness. There is no interval of visibilities excluded from the equivalence. The characterization does **not** assert finite-time equality testing for a computable real, or a terminating Turing decision on all boundary inputs.

## 1. Ingredients with fixed dimensions

Use normalized Lebesgue measure on angle tori. Variables $x$ comprise $D$ angles, variables $y$ comprise $E$ angles. In dimension $m$ use $m^2$ angles for a unitary. Eliminate below the diagonal column by column, bottom to top, by left multiplication on adjacent rows with complex rotations

$$
\begin{pmatrix}
\cos t & e^{iu}\sin t\\
-e^{-iu}\sin t &\cos t
\end{pmatrix}.
$$

The rotation kills the lower coordinate of any two-vector for suitable $t,u$. Take the product of inverses in elimination order followed by the diagonal of independent phases. This covers all unitaries, including singular choices of the rotation coordinates. Each partial derivative has operator norm at most one by the product formula.

Use $n^2$ angles of $x$ for such a unitary of size $n$, and write $V$ for its first $a$ columns. Put $M_i=V^*|i\rangle\langle i|V$ for $1\le i\le n$. These cover all rank-one-or-zero POVMs with $n$ labels, since stacking their row factors gives an isometry. Use the $y$ unitary of size $b$ to define $w$ as its first column, giving every pure Bob state.

For each $i$ use $b^2$ remaining $x$ angles for a Hermitian $H_i$. Independently set each diagonal and each real and imaginary upper off-diagonal coordinate to $\cos t/(2b)$. Complete by Hermitian symmetry. These boxes contain a neighborhood of zero, have $\|H_i\|\le1$ by the row sums, and each partial derivative has norm at most one.

Form

$$
q(x)=\operatorname{Tr}\rho\sum_i M_i\otimes H_i,\quad
h_i(x,y)=w^*H_iw,\quad
g(x,y)=\tfrac12(q(x)-\max_i h_i(x,y)).
$$

All three types of quantities have modulus at most one. The first operator is a compression by $V\otimes I$ of a block diagonal contraction. Changing any single angle by arc length $s$ changes $g$ by at most $s$. Indeed for a rotation, differentiating a compression or vector expectation costs at most two before halving. For an $H$ coordinate both terms cost at most one, and a maximum preserves this Lipschitz bound.

## 2. Explicit coefficient recipe

For each $j$ start afresh with $T=4^j$, $\gamma=2^{-j}$. Put $u_i=(1+h_i)/2$, and replace the response maximum by

$$
B_T=\sum_{k\in\{0,\ldots,T\}^n}
\left(2\frac{\max_i k_i}{T}-1\right)
\prod_i {T\choose k_i} u_i^{k_i}(1-u_i)^{T-k_i},
\qquad f=(q-B_T)/2 .
$$

Thus $|f|\le1$ and

$$
0\le g-f\le e_j=\frac{a}{2\sqrt T} . \tag{2}
$$

Indeed $B_T$ averages the maximum of independent rescaled binomial proportions. Jensen gives the first inequality. The expected largest absolute coordinate error is at most the square root of the sum of coordinate variances, at most $\sqrt{n/T}$ in the rescaled coordinates, before the final halving.

Substitute $\cos t=(z+z^{-1})/2$, $\sin t=(z-z^{-1})/(2i)$ and $e^{it}=z$ in each torus coordinate. Write $[\,\cdot\,]_x$ or $[\,\cdot\,]_y$ for the simultaneous constant term in those variables, equal to normalized integration. Start with $P_1(x)=Q_1(y)=1$. For $t=1,\ldots,T$ compute simultaneously

$$
p_t=P_t/[P_t]_x,\qquad v_t=Q_t/[Q_t]_y,\qquad
a_t=[f p_t v_t]_{x,y},
$$
$$
P_{t+1}=P_t(1+\gamma[f v_t]_y),\qquad
Q_{t+1}=Q_t(1-\gamma[f p_t]_x).
$$

Return $A_j=T^{-1}\sum_t a_t$. Since $\gamma\le1/2$, unnormalized weights stay strictly positive. All divisions therefore use strictly positive real quantities. Conjugation on the torus inverts monomials and conjugates coefficients. Thus these are finite rational arithmetic formulas in state coordinates. Common denominators can be cleared in (1) to yield a specified countable list of polynomial inequalities. No measurements, ensembles, unknown optimization values or auxiliary matrix feasibility problems occur in the sign test.

## 3. Identification of the scalar

For the proof only, define
$G_*=\min_{\nu}\max_x\int g(x,y)\,d\nu(y)$ over probability measures on the $y$ torus. The minimum exists by weak compactness and lower semicontinuity. The zero witness is available, so $G_*\ge0$.

Rank-one-or-zero POVMs of length $n$ suffice. In any fixed finite outcome set, decompose into extremals by finite-dimensional convexity. An extremal with ranks $r_i$ has $\sum r_i^2\le a^2$, since otherwise Hermitian perturbations within the supports have a nonzero solution with zero sum, allowing a small perturbation of either sign. Refining into eigenvectors thus uses at most $n$ labels. For a finite collection, one can take all finitely many refinements together, then coarse grain and mix the responses.

If the state is unsteerable, for every finite list of $x$ there exists a single hidden ensemble simulating its settings. Refine hidden states to pure ones. Its measure $\nu$ satisfies $\int g(x,y)d\nu\le0$ on that list by bounding each response average by the largest score. These are closed conditions on the compact space of probabilities, so the finite intersection property gives $G_*=0$.

Conversely take a minimizing $\nu$ at zero and fix finitely many rank-one-or-zero POVMs. The assemblages simulated with that $\nu$ are a compact convex set. Indeed one can use probabilities on the product of the $y$ torus and the finite set of deterministic response tables, constrained to have marginal $\nu$, and take a continuous finite moment map. Its support function for a family of scores is the sum over settings of $\int\max_i h_i\,d\nu$, choosing the first maximizer at ties. A strict separation of the quantum assemblage would persist after common positive rescaling into the score boxes. But each setting separately satisfies the opposite weak inequality by $G_*=0$. Thus simulation holds. Grouping by response table and averaging hidden states gives a finite model as in the question.

## 4. Error and extraction

Use the following direct estimate on either torus of dimension $k$. Let $c_t$ be the update payoff bounded by one for the player in question, so the weight factor is $1+\gamma c_t$. Let $\bar c_t$ denote its mean under that round's normalized weight. The final unnormalized integral has log at most $\gamma\sum_t\bar c_t$, by its product of successive normalization factors. On any box $U$, its log is at least

$$
\log |U|+\gamma\sum_t \mathbb E_U c_t -T\gamma^2
$$

by Jensen on that box and $\log(1+z)\ge z-z^2$ for $|z|\le1/2$. Use a box of arc radius $\pi/T$ about a prescribed action, of normalized measure $T^{-k}$. Thus the average box payoff is at most the average played payoff plus $\gamma+k\log(T)/(\gamma T)$. Replacing a box average of a **true** payoff by its center costs at most $\pi k/T$. The combined allowance is at most $r_j(k)$.

For the $x$ player use $c_t=[fv_t]_y$ and (2) to compare the box payoff to the true payoff. For the $y$ player use $c_t=-[fp_t]_x$ which already dominates the true negative payoff. With $\bar p,\bar v$ the averages of the normalized densities this gives

$$
\max_x [g\bar v]_y\le A_j+r_j(D)+e_j,\qquad
\min_y [g\bar p]_x\ge A_j-r_j(E).
$$

Integrating the second inequality against any candidate $\nu$ bounds its maximum from below. Inserting $\bar v$ into the minimization gives

$$
 A_j-r_j(E)\ \le\ G_*\ \le\ A_j+r_j(D)+e_j. \tag{3}
$$

This proves $G=G_*$, absolute uniform convergence by summable errors, and (1), including the equality case. In particular a positive margin $G_*$ must have a witness by any level with $r_j(D)+r_j(E)+e_j<G_*$.

**A finite witness from one failed sign.** Use the true payoff in the extraction to preserve the one-sided bound.

Let $s=A_j-r_j(E)>0$. Partition the $x$ torus into $m^D$ equal cells with $m>2\pi D/s$. For each cell take its center as one measurement with its scores, weighted by the integral of $\bar p$ over the cell. These weights are elementary integrals of finite trigonometric polynomials. For **every** pure hidden state the weighted mean payoff is at least $s-\pi D/m>s/2$, hence positive also against any ensemble. The same weights and scores therefore separate the finite assemblage from all hidden-state models. This extraction is optional and plays no role in computing the signs.

## Scope and relation to prior work

The hidden-ensemble support-function viewpoint is related to [Nguyen, Milne, Vu and Jevtic](https://arxiv.org/abs/1706.08166). For converging linear-programming bounds see [Porto et al.](https://arxiv.org/abs/2506.03045). The contribution here is the explicit coefficient-only scalar with a uniform modulus, a purely polynomial sign list and constructive extraction from a failed sign. Neither the number of input measurement settings nor a proposed hidden-state distribution is a parameter to the test. This is an analytical zero-set description, potentially very costly, with no claim of deciding equality from a finite prefix.

## 5. A settings bound and calibration

The number of settings needed at positive margin can be much smaller than the partition count. Suppose $\int g(x,y)\,d\mu(x)\ge s>0$ for all $y$, as above. Take an $m$-mesh in the hidden-state angles with $m>4\pi E/s$. Sample $N$ independent settings with scores from $\mu$. For each of the $m^E$ mesh centers, the probability of a drop by at least $s/2$ is at most $\exp(-Ns^2/8)$ by the bounded-variable Hoeffding inequality for $[-1,1]$. Thus

$$
N>8E\log(m)/s^2
$$

suffices for existence of an equal-weight witness, with payoff above $s/4$ everywhere by continuity. This count is independent of Alice's input dimension at fixed normalized margin.

For a product input take the hidden measure to be any pure decomposition of the Bob marginal. Every score is bounded by averaging the best hidden response, giving zero. For the maximally entangled two-qubit input take the three Pauli bases with equal weights, pad by two null outcomes and give the physical outcomes scores $\pm\sigma_k^\mathsf{T}/4$ with zero on padding. They are in the boxes. The quantum score is $1/4$ per setting, while the mean response maximum on a pure Bloch vector $r$ is $\sum_k|r_k|/12\le1/(4\sqrt3)$. Hence $G\ge(1-1/\sqrt3)/8>1/20$. Equation (3) then forces a failed polynomial sign by an explicit finite level, independent of computing the large polynomials themselves.
