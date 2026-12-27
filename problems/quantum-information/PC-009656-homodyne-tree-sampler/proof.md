# PC-9656 · Sampling dense unbalanced homodyne circuits by the ranks of occupied-mode cuts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Fix finite positive squeezings as in the question. For bit complexity take rational circuit data or entries in a fixed real algebraic number field, including the sine and cosine of the phase and the squeeze scale factors. Let $J$ be the $m$ photon-added or photon-subtracted modes. Supply a binary tree with these modes as leaves. At every edge let $A,B$ be its two sets of leaves. Define
$$
 w=\max_{A|B}\operatorname{rank}_{\mathbb R}\Sigma_{A,B}.
$$

**Theorem.** There is a classical sampler with total variation error $\epsilon$ on the requested bins of width $\eta$, in time
$$
 (m+1)^{O(w+1)}\operatorname{poly}(\text{input length},M,1/\epsilon,\log(1/\eta)).
$$
Here $m$ may be linear in $M$, $O$ arbitrary, both eigenspaces of $\Sigma$ extensive, and the unoccupied part unrestricted. For example $\Sigma=I-2uu^t$ with a dense unit vector $u$ gives $w\le1$. One can also use a dense completion of an occupied compression with bounded cut ranks. The result does not assume sparse support or low total matrix rank. It leaves general cuts of growing rank open.

## Sufficient statistics of the Gaussian reference experiment

Use real quadratures scaled so vacuum Wigner density is standard normal. A normalized added or subtracted squeezed vacuum is a squeezed one-photon state, up to a phase, by conjugating the ladder operator through the squeeze. Before input squeezing its Wigner density relative to the standard normal is $x_1^2+x_2^2-1$. This follows from the first excited wavefunction $\sqrt2 q$ times the ground wavefunction by the Wigner transform (the product at $q\pm y/2$ gains the factor $2q^2-y^2/2$, whose Fourier transform gives $2q^2+2p^2-1$ in unscaled units).

For a Gaussian reference let $X$ be a standard normal vector of length $2M$, and
$$
 Y=H X+\xi,\quad V=HH^t+R,\qquad \xi\sim N(0,R)
$$
with independent detector vacuum noise of the squeezed seed covariance $R$. The real matrix $H$ applies the common input squeeze and then the passive optical transformation. The measured coordinates are displacement coordinates in the chosen units. Fixed calibrations are applied before final binning. The Gaussian convolution follows from the phase-space trace identity for a displaced Gaussian effect (insert the two Wigner Fourier integrals and integrate momentum to identify opposite relative coordinates). The physical distribution is this reference output reweighted under the joint integral by
$$
 F(X_J)=\prod_{j\in J}(X_{j,1}^2+X_{j,2}^2-1).
$$
The weight can be negative. No sampling from that signed law is required.

Write $H_J$ for the occupied columns. Form
$$
 Z=H_J^tV^{-1}Y,\qquad K=H_J^tV^{-1}H_J.
$$
Under the reference, $Z$ has covariance $K$ and is the conditional mean of $X_J$ given $Y$. The conditional covariance is $I-K$. Thus the likelihood ratio depends only on $Z$. Complete $Z$ by independent standard Gaussian coordinates $W$ under the reference, using a $V$-orthonormal row basis of the complement of its coefficient rows. This is an invertible linear coordinate change. $W$ retains its Gaussian law independently after reweighting. The spectra of $V,K$ have positive dimension-independent lower and upper bounds from the fixed squeezings and orthogonality. The coordinate change and its inverse likewise have bounded norms.

In mode-major order $K$ has the form
$$
 K=I_m\otimes C_0+\Sigma_{JJ}\otimes C_1
$$
with real two-by-two matrices $C_i$. Indeed the output real $O$ cancels since the seed is identical on every mode. In an eigenbasis of $\Sigma$, the full $H^tV^{-1}H$ has one fixed two-by-two block per sign of the eigenvalue. Transforming back gives the displayed identity by the two spectral projections. Consequently the cut ranks of $K$ are at most $2w$.

## All scalar prefix densities

Let $S$ be any selected real coordinates of $Z$, allowing half of a mode. At $z_S$ the physical density is the Gaussian density of covariance $K_{SS}$ times $\mathbb E F(U)$ for
$$
 U\sim N(\mu,Q),\qquad
 \mu=K_{:S}K_{SS}^{-1}z_S,\qquad Q=I-K_{:S}K_{SS}^{-1}K_{S:}.
$$
This follows by conditioning the original Gaussian integral. Across any tree edge, restriction to selected rows and columns preserves the cross-rank bound. Inversion of the positive principal block preserves it as well by the block inverse formula with a Schur complement. Off-diagonal ranks of a product add at most, by block multiplication. Hence $Q$ has cross ranks at most $6w$.

Here is an explicit polynomial contraction. For each node with leaf set $A$, let $L_A$ have independent columns spanning the range of $Q_{A,\bar A}$ using both quadratures per mode. Store the polynomial
$$
 P_A(h)=\mathbb E\prod_{j\in A}\bigl(\|U_j+(L_Ah)_j\|^2-1\bigr).
$$
It has degree at most $2|A|$ in at most $6w$ variables. A leaf uses its squared shifted mean plus the trace of its covariance minus one. For siblings $A,B$ with parent $D$, compute
$$
 Q_{AB}=L_A C L_B^t,\quad (L_D)_A=L_A F_A,\quad (L_D)_B=L_B F_B.
$$
These equations are solvable from the definitions of the column spaces. Then
$$
 P_D(h)=
 \left[
 \sum_{k=0}^{2m}\frac{(\partial_a^t C\partial_b)^k}{k!}
 P_A(a)P_B(b)\right]_{a=F_A h,\ b=F_B h}.
$$
Indeed the generating function of the joint Gaussian equals the product of the marginal generating functions times $\exp(t_A^tQ_{AB}t_B)$. Differentiation in the mean shifts supplies the two factors of the cross term in that exponential. Comparison of coefficients proves the rule for every polynomial, with a terminating series. Empty column spaces cause no problem. The root gives the scalar moment.

The number of coefficients, differentiations and polynomial multiplication operations is $(m+1)^{O(w+1)}$. Basis columns can be selected directly from $Q$. All basis changes are solutions of polynomial-size linear systems. Rational or fixed-field bit lengths stay polynomial by determinant bounds and the moment formula itself. In detail, clear one common denominator for all matrices and means. A degree-$2m$ Gaussian moment is a sum of products of at most $2m$ entries with at most factorially many summands by Gaussian pairings and multinomial expansion. Intermediate derivative and substitution steps add polynomially many factors per tree level and factorial-size integer coefficients, still polynomial in bit length. Holding one real coordinate symbolic adds one variable and yields each next-coordinate density as a degree-$2m$ polynomial times a univariate Gaussian with constant prefactor.

## Finite precision and the original bins

We give details since the binning is exponentially fine and the change of coordinates can rotate every cell. Let $d=2M$ and $T$ be the inverse map from $(Z,W)$ to calibrated outcomes. Under the physical law every coordinate has bounded second moment. This follows directly from the reweighted integral since on an occupied pair its normalized second moments change from 1 to 3 and different pairs remain uncorrelated. Choose a polynomial radius $R_0$ so the probability outside $[-R_0,R_0]^d$ is below $\epsilon/8$ by the second-moment bound.

On that box all prefix densities in the new coordinates and their first derivatives are bounded by a common $B=\exp(\operatorname{poly}(M,\log(2+R_0)))$. Indeed their Gaussian factors have bounded inverse covariance and determinant factors at most a constant to the $d$th power. Conditional means are $O(\sqrt d R_0)$ in norm, pair covariances bounded, and the preceding moment expansion has at most $(2m+2)! 4^{m+1}$ terms before differentiation, each bounded by $(1+c\sqrt d R_0)^{2m+2}$ for a fixed optical constant $c$. Enlarging $c$ covers derivatives and independent Gaussian coordinates. A computable crude bound such as $[c'(d+2)(R_0+2)]^{10(d+2)}$ suffices.

Partition each coordinate interval dyadically to width $h$. Sample one coordinate at a time by binary splits. Use a separate overflow event for the tails. At a node with $k$ previous cells, estimate each joint mass for those cells and a next-coordinate interval $I$ by
$$
 h^k\int_I f_{k+1}(\text{previous midpoints},x)\,dx.
$$
Here $f_{k+1}$ denotes the physical marginal. The overflow mass uses the previous density minus the integral over the box interval. Clip negative numerical masses and normalize siblings, choosing arbitrarily at total zero. For each level of the next-coordinate splits, summed over all prefix cells and intervals, the integrated midpoint error is at most $d h B(2R_0)^{d+1}$ by the derivative bound, with at most a factor two for overflow (take $R_0\ge1$). At any parent with true child masses $p_i$ and nonnegative approximate masses $q_i$, the parent probability times conditional TV is bounded by $\sum_i |p_i-q_i|$ by normalization, also if all $q_i=0$. The usual sequential coupling therefore adds these errors over just $O(d(1+\log(2R_0/h)))$ levels. There is no lower bound assumption on a prefix probability.

Only polynomially many nodes are visited. The total number of possible nodes is at most $O(d(1+\log(2R_0/h))(1+2R_0/h)^{d+1})$. Request enough absolute integration accuracy that even that many errors sum below $\epsilon/8$. The needed bit precision is polynomial in $M,\log(1/h),\log R_0,\log(1/\epsilon)$. Integration is polynomial-time at that precision. For example Taylor expand the Gaussian exponential on the finite interval, where its quadratic exponent is polynomially bounded, and integrate polynomial terms exactly. The factorial remainder handles the extra polynomial number of bits needed for coefficients. Determinants, square roots and constants in the normalizations are evaluated to the same guarded precision. Approximate categorical choices to total error below $\epsilon/8$ by rounding probabilities to dyadic numbers.

Return the transformed cell center rounded to the requested bins. Approximate $T$ accurately enough that the within-cell plus numerical output error is $O(\sqrt d h)$ per coordinate. Such precision follows by orthogonalizing the complement via linear solves and square roots (one may first use exact unnormalized Gram–Schmidt in the fixed field, then normalize). A disagreement inside the box requires a point within that distance of one of $O(d(1+\sqrt d R_0/\eta))$ bin hyperplanes. The preimage of each strip has box volume at most $O(dh)(2R_0)^{d-1}$ by slicing along the largest component of its normal, since $T$ has bounded inverse. Multiply by $B$ to bound its probability. Taking $h$ dyadically small makes both this error and the summed midpoint error below $\epsilon/4$ each with $\log(1/h)$ polynomial in the claimed parameters. Including overflow gives total error below $\epsilon$. In particular the algorithm never enumerates the grid.
