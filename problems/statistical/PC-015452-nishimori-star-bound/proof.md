# PC-15452 · Absence of square-lattice Nishimori order through $p=861/1000$

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** In the plus-boundary square boxes of PC-15452, for every $1/2\le p\le861/1000$ on the Nishimori line the disorder-averaged mean magnetization per site tends to zero. In particular
$$
p_N\ \ge\ 861/1000.
$$
This meets the requested strict milestone $p>0.86$ for absence. The exact threshold is open.

The key estimate is a four-edge comparison with independent half-probability erasures. It holds for **all** input distributions on a plaquette and all square-integrable targets observed through it. This accommodates the posterior distribution produced by neighboring squares. A 45-number rational certificate in `verify.py` proves the finite inequalities. Run `python3 -I verify.py` in this directory. No numerical optimizer or small-eigenvalue tolerance enters the verification.

## 1. Comparing estimates on a plaquette

Use four-bit masks for signs, with a set bit representing a minus sign. Write $\oplus$ for symmetric difference, $\chi_s(x)=(-1)^{|s\cap x|}$, and $\mathcal X$ for the eight even masks. The four true edge products around a square give $X\in\mathcal X$. Let $X$ have arbitrary law $\pi$, jointly with a real target $T\in L^2$. Compare two experiments, with fresh randomness independent of $(T,X)$.

* In experiment B, observe $Y=X\oplus Z$ with independent sign noises having mean $\eta=361/500$. In particular $\mathbb E[\chi_s(Y)\mid X=x]=\eta^{|s|}\chi_s(x)$.
* In experiment E, choose a uniformly random mask $U$ among all 16 and observe $(U,X\cap U)$.

We prove
$$
\mathbb E\big[\mathbb E[T\mid Y]^2\big]
\ \le\ \mathbb E\big[\mathbb E[T\mid U,X\cap U]^2\big]. \tag{1}
$$
It suffices to transfer each real function $f(Y)$ to a function $g(U,X\cap U)$ with the same mean conditional on $X$ and no larger unconditional second moment. Indeed the value of either experiment is the supremum of $\mathbb E[2T f-f^2]$ over its estimators, by completing the square. Conditional independence given $X$ preserves the mixed term. We may drop any constant term of $f$ and add it back at the end since the means agree.

Expand $f=\sum_{s\ne0}v_s\chi_s$ on all sixteen masks. For each nonempty $s$ use an array $A_s(u,x)$ with $x\in\mathcal X$, depending on $x$ only through $x\cap u$, such that
$$
\frac1{16}\sum_u A_s(u,x)=\eta^{|s|}\chi_s(x). \tag{2}
$$
Define
$$
g(u,x\cap u)=\sum_{s\ne0}v_s\sum_{y\in\mathcal X}
\pi(y)\chi_s(y) A_s(u,x\oplus y).
$$
This is observable, since the shift by a known summation index $y$ requires only the observed bits. Equation (2) proves the required conditional mean identity. The average over $y$ occurs **before** taking the square.

To compare second moments, for ordered $x,y,z\in\mathcal X$ define the matrix indexed by nonempty $s,t$ by
$$
D_{st}(x,y,z)=
\eta^{|s\oplus t|}\chi_{s\oplus t}(x)
-\frac{\chi_s(y)\chi_t(z)}{16}\sum_u A_s(u,x\oplus y)A_t(u,x\oplus z).
$$
The first term is the conditional product moment of the noisy Walsh functions. The second uses two independent summation indices for the square of the deterministic average. Direct expansion yields
$$
\mathbb E[f(Y)^2]-\mathbb E[g(U,X\cap U)^2]
=\sum_{x,y,z}\pi(x)\pi(y)\pi(z)\,v^\top D(x,y,z)v .
$$
Thus it suffices for the sum of $D$ over the six permutations of each triple to be positive semidefinite, counting repetitions. Each sum is symmetric by interchanging $y,z$. This is a finite sufficient condition, valid including when $\pi$ vanishes on part of its alphabet.

## 2. Exact certificate

Here is the full decoding rule for the list `DATA` at the top of the accompanying script. For $|u|\le2$, sort all distinct tuples
$$
(|s|,\ |u|,\ |s\cap u|,\ |s\cap u\cap x|,\ |(u\setminus s)\cap x|)
$$
lexicographically over nonempty masks $s$ and even masks $x$. Assign the 45 entries in order, divided by $10^8$. For each fixed $s,x$ put the same value in the five remaining positions $|u|\ge3$, namely
$$
\left(16\eta^{|s|}\chi_s(x)-\sum_{|u|\le2}A_s(u,x)\right)/5 .
$$
These positions reveal $x$ fully, by even parity. This proves observability and (2), which the script checks independently by enumeration.

To verify the matrix condition the script scales each $D$ by $16b^2$, where $b=5\cdot10^8\cdot500^4$, so all entries are integers. It enumerates all $\binom{10}{3}=120$ triples with repetition, sums the six ordered matrices, checks symmetry and uses fraction-free elimination to test all 15 leading principal minors of each sum. In detail, starting with previous pivot 1, update the trailing submatrix by
$$
M_{ij}\longleftarrow
\frac{M_{kk}M_{ij}-M_{ik}M_{kj}}{\text{previous pivot}}
\quad(i,j>k).
$$
These pivots are the successive leading determinants by the bordered-minor identity, equivalently by induction using Schur complements. All divisions are exact and all 1,800 pivots strictly positive. Sylvester's criterion proves (1). The prior enters the proof only through the nonnegative triple weights, so no discretization of the prior is needed.

## 3. The plus-boundary spin glass

Use independent uniform latent spins $S_i$ in the free part of the finite box, and fix the boundary spins to $+1$. Observe $Y_{ij}=S_i S_j\xi_{ij}$ on each bond, with independent $\Pr(\xi_{ij}=+1)=p$. For $K=\frac12\log(p/(1-p))$, the posterior is exactly the plus-boundary Ising measure with signed couplings $K Y_{ij}$. Write $m_i(y)$ for its magnetization. Changing spin variables by the latent signs preserves the fixed boundary, so $m_i(Y)=S_i m_i(\xi)$. Consequently
$$
\mathbb E_\xi m_i(\xi)
=\mathbb E[S_i m_i(Y)]
=\mathbb E[m_i(Y)^2].
$$
The right side is nondecreasing in $p\ge1/2$, since independent extra flips simulate every lower reliability and conditional Jensen applies. It suffices to take $p=861/1000$, giving precisely the $\eta$ of (1).

Color the elementary faces black and white. Complete the graph to a union of the black plaquettes meeting its edge set, retaining the original known boundary and assigning all new vertex spins to $+1$ outside it. Adding observations can only increase the posterior second moment. All four-edge blocks are edge-disjoint, with possible shared vertices. Conditional on the data from every other block, (1) applies to the current four edge products and target $S_i$. Indeed the current noises are fresh and the true products still have even parity. Iterate until every edge is independently revealed with probability $1/2$ or erased.

In this final experiment the posterior mean squared is the indicator that $i$ is connected by revealed edges to a fixed spin. Inside a component without a fixed spin the simultaneous sign reversal remains equiprobable. At distance at least $r$ from the fixed boundary the averaged magnetization is therefore at most the full square-lattice bond-percolation probability that the origin reaches distance $r$ at density $1/2$. This tends to zero by Harris's nonpercolation theorem at equality. The fraction of sites within distance $r$ of the boundary vanishes at fixed $r$ as the box grows. First taking the box limit and then $r\to\infty$ proves the result.

## 4. Independent check using event probabilities

A second script `verify_indicators.py` shares just the 45 recorded integers with the first one. Use the fifteen indicators of individual nonzero outputs as a basis modulo constants. For the event $Y=b$ the desired conditional mean at $x$ is $P_x(b)=\prod_j[0.861\,1_{x_j=b_j}+0.139\,1_{x_j\ne b_j}]$. For each fixed pilot $y$ reconstruct its short-mask estimator by Walsh inversion, including the constant term $1/16$. Fill all five long masks with the same value to give mean $P_x(b)$ over masks. Write the result as $H_b(x,y,u)$. Verify the sum over all sixteen events is one, mean preservation and dependence only on revealed coordinates for every pilot. There is no positivity requirement on an estimator.

In this basis the matrix before symmetrization has entries
$$
 \mathbf 1_{a=b}P_x(a)-\frac1{16}\sum_u H_a(x,y,u)H_b(x,z,u).
$$
The script multiplies each term by $16(80\cdot10^{12})^2$, sums all six orderings, and tests positive definiteness by successive exact rational Schur complements removing the **last** row and column. This verifies the same comparison starting from the noisy probabilities directly. Both files are self-contained.
