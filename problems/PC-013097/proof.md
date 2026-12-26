# Exactness on forests, an extensive obstruction, and inverse-logarithmic resolution

I use the definition in PC-13097, including positivity on disconnected sets. For $n\ge k$ the condition implies positivity for smaller subsets by tracing out. The following are partial results on the complexity question.

1. For $k=2$ the problem is in P at the stated precision, even on a forest of arbitrary degree. The projection onto edge marginals is exactly the positive, overlap-consistent edge data.
2. For each fixed $k\ge3$ the analogous interval-density SDP can miss a positive **constant fraction** of the total norm on long chains. This holds for translates of a single interaction.
3. For every fixed $k$ there is an additive $\epsilon L_H$ algorithm of cost $4^{O(k/\epsilon)}$ times a polynomial in input size and precision length. In particular inverse-logarithmic relative promise gaps are in P.

## Two sites

Write $F_j=(I+r_j\cdot\sigma)/4$ for the tetrahedral effects and $D_j=(I+3r_j\cdot\sigma)/2$ for their dual. Both consist of Hermitian matrices, $\operatorname{tr}D_j=1$ and $\operatorname{tr}D_j F_i=\delta_{ij}$. Thus an arbitrary probability law of the four-valued site variables uniquely reconstructs a candidate operator by averaging tensor products of $D_j$. Marginalization commutes with reconstruction.

On a tree take any positive trace-one edge densities with consistent vertex reductions. Measure each edge with the product tetrahedral effects to obtain ordinary edge laws. Glue these into a Markov tree by sampling a root and then children conditionally on parents. Conditionals on null parent outcomes can be arbitrary. The prescribed edge marginals are recovered exactly.

For non-neighbors $u,w$ use induction on distance. Choose an interior vertex $v$ of their path. By induction both $uv$ and $vw$ reconstruct to positive densities. For any outcome $j$ of positive probability at $v$, the reconstructed conditional at $u$ is the partial trace of the positive edge or pair density sandwiched by $\sqrt{F_j}$ on $v$, divided by the outcome probability. It is a density operator. The same holds for $w$. Given $j$, the classical variables at the two endpoints are independent, so the reconstructed $uw$ density is a mixture of products of these conditional densities. This proves positivity on **all** pairs. Use independent components on a forest. Necessity is immediate.

Energy minimization is now an SDP of linear size in local densities. In trace and overlap coordinates the all-maximally-mixed point gives a relative interior ball of inverse-polynomial radius, e.g. use independent Pauli coefficients for each site and each two-site correlation. The outer radius is polynomial. Weak optimization therefore resolves every inverse-polynomial relative gap. Normalize the input by a sum of local Frobenius norms if desired, which is within a fixed factor of $L_H$. The one-site case separates trivially.

## Why the same argument breaks at three

Put $W_k=k^{-1/2}\sum_{j=1}^k |0\cdots010\cdots0\rangle$ with the 1 in position $j$, and take the sum of $I-|W_k\rangle\langle W_k|$ over consecutive windows. The local SDP assigning each window its own density and agreeing on all overlaps gives zero by permutation symmetry. Even the tetrahedral window laws glue as classical distributions by conditioning on the last $k-1$ symbols. But positivity for **every** triple obstructs such a zero.

For a quantitative estimate work in a segment of length $m>k^2/2+k$. Let $e$ be its energy from windows entirely inside it, and set $\mu=1-2/k,\ \nu=1-4/k$. Each window has trace distance in full norm at most $2\sqrt e$ from its pure target by the pure-state fidelity bound. For instance this bound follows by purifying with a vector projecting onto the target with probability at least $1-e$. Single-site $Z$ expectations and neighboring $ZZ$ expectations are therefore within $2\sqrt e$ of $\mu,\nu$. Every adjacent antisymmetric probability is at most $e$ because its projector annihilates the target. For a third site anywhere, the three-site density is positive. On its purification the norm of the difference caused by swapping that adjacent pair is at most $2\sqrt e$, by the swap's two eigenvalues. Hence moving one endpoint of a $ZZ$ test one step towards the other changes its expectation by at most $4\sqrt e$. Every pair expectation is within $(2+4(m-2))\sqrt e$ of $\nu$.

For the underlying classical law take $z_i=\operatorname{tr}(Z D_{\alpha_i})=3r_{\alpha_i,z}$. Use a Pauli axis for which all four $z_i^2=3$, available by orienting axes along the midpoints of opposing tetrahedron edges. Define the target $W_k$ in this local basis. Equivalently for any fixed conventional basis one can keep its $Z$, use $z_i^2\le9$ and increase the segment length as below. First and distinct-site second moments equal the corresponding operator moments. Consequently in the aligned axes
$$
 0\le {\mathbb E}(\textstyle\sum_i z_i-m\mu)^2
 \le (2+4/k)m-4m^2/k^2+B_m\sqrt e,\qquad
 B_m=m(m-1)(2+4(m-2))+4m^2 .
$$
The constant term is strictly negative. This bounds $e$ below by the square of its absolute value divided by $B_m^2$. With arbitrary fixed axes add $6m$ to the right and choose $m>2k^2+k$ instead. The latter version permits rational interactions without any rotation. Disjoint segments add, and every ignored window has nonnegative energy. This proves an extensive gap. Triple positivity supplied the distant spectator in the swap estimate, explaining exactly why it does not obstruct the two-site construction.

## Short blocks suffice at coarser accuracy

Use blocks of length at most $b=\lceil 8k/\epsilon\rceil$, with the $b$ possible cut offsets. Each term crosses a cut in at most $k-1$ offsets. Choose an offset with small total crossing weight using Frobenius norms or operator norms. For operator norms this weight is at most $(k-1)L_H/b$. If using Frobenius norms, enlarge $b$ by $2^{k/2}$ or use constant-factor spectral norm approximations instead. Drop the crossing terms. Solve each block exactly to tolerance using probabilities of its $4^b$ words and PSD constraints on all subsets of size at most $k$. Uniform probabilities give strict feasibility. In the simplex affine space the inner radius is at least $2^{-O(b+k)}$ by the uniform coordinate margin and $\|D_j\|=2$. Matrix sizes and numbers of constraints are polynomial in $4^b$ for fixed $k$. Ordinary weak SDP optimization thus has the stated cost with operator norm cuts (constant-factor upper estimates obtained by diagonalizing the fixed-size terms with sufficient precision work as well).

Any globally feasible density restricts to feasible blocks, and the product of feasible blocks is globally feasible. Its tetrahedral law is a product, and each required reduction is a product of positive reductions. Therefore the block optimum for the truncated Hamiltonian is exact. Restoring crossing terms changes any feasible expectation by at most their total weight. Taking block tolerances with sum below $\epsilon L_H/2$ proves the estimate. This does not yield polynomial time at the inverse-polynomial promise for $k\ge3$, nor prove hardness there.
