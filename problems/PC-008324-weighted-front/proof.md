# Weighted fronts, prescribed plateaux and a fixed-interaction time dilation

Partial result for order-one simultaneous targets. General autonomous logarithmic scrambling and the general fastest-drive problem remain open.

## Revision and scope

### Which optimization?

Fix the normalized terms and probes and optimize over the allowed bounded coefficient functions of time, with no external slew constraint. Require the displayed targets, or a common lower bound $b_j\ge b_*>0$ independent of size **and competing drive**. The tree and bridge constructions below select terms realizing these costs. They do not assert that every microscopic realization attains them.

For the tree axes, replace each quarter-turn by a tiny positive angle $\lambda<\pi/4$ and then turn off all couplings. At fixed finite size each path has a Pauli component propagated by selecting a sine at every path edge and cosines on all other edges. Different edge subsets give different X supports on the nonroot children, so this nonzero coefficient cannot cancel. Every target has positive final commutator, possibly arbitrarily small. The total duration tends to zero with $\lambda$. Bare positivity therefore gives a zero infimum.

Use the passive extension below on the same enlarged space for all $s$, retaining the probes on the active factor. For coefficient histories $u_e(t)$ the active evolution is exactly that of the undilated terms at time $\tau=st$ with coefficients $u_e(\tau/s)$. Time ordering is preserved and the passive evolution factors out even if its own generators fail to commute. The inverse history map is $v_e(st)$. Pointwise strength constraints and plateau targets are preserved both ways. Hence the fixed-term infima obey $T_s^*=T_1^*/s$ including infinite values. We compare the same time-rescaled class of drives. A fixed absolute bandwidth or deadline could break this argument.

For the finite autonomous path use the simultaneous tolerance for the entire first interval $[AN,2AN]$ of length $AN$, with $A$ chosen from the tolerance and the path cutoff then chosen as below. The window is certified before significant end reflection. Later recurrences are allowed. Neither a one-time crossing nor eternal pointwise convergence defines that window.

## What can be determined

We use exactly the single-source, specified-probe criterion of [PC-8324](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8324). This distinction matters even among static Hamiltonians. All sharp driven bounds below use the common plateau convention above.

* With bounded incident strength and order-one plateaux, there are universal size, weighted layer and cut obstructions. They apply without any typicality assumption, including for static Hamiltonians. A sequence of single-edge bottlenecks costs the **sum of inverse strengths**, even at widely differing scales.
* On every weighted tree the fastest admissible driven scaling, for suitable fixed two-site axes and local probes, is exactly the largest root-to-vertex sum of reciprocal edge weights, up to constants. For comparable order-one weights on any bounded-degree graph the answer is the source eccentricity. In particular logarithmic radius is then necessary and sufficient for permitting logarithmic scrambling. A parallel bridge example has a different sharp cost, the reciprocal Euclidean norm of its strengths.
* For given static interactions there is an additional spectral interference condition, given below. There is no graph-only upper scaling, even for **time-independent, connected, genuinely two-site terms with fixed norms**, the same local dimension and the same probes and plateaux. We prove this by an autonomous example with a linear relaxation time, a macroscopic plateau interval, and arbitrary independent dilation of its time on exactly the same weighted graph. The general construction applies to any static exponent available on a graph.

These are constraints and matching regimes, not a universal graph exponent. The [upheld challenge #2962](https://github.com/OpenRSI-Foundation/physics-commons/issues/2962) already observes a driven echo ambiguity. None of the bounds or static separations below uses an echo. We give a typical-law example as well, since a random-drive question needs a law.

## Universal bounds

Let $b_j>0$ denote the late value, $\epsilon<1$ the tolerance and $a_j=(1-\epsilon)b_j/4$. Write $g=\max_i\sum_{e\ni i}w_e$ and keep $k$ fixed. The bounded incident absolute strength normalization means $g=O(1)$. For other normalizations keep $g$ explicitly. All Hilbert–Schmidt norms below use normalized trace. Let $P_i$ select product-operator strings nonidentity at $i$, using identity and a traceless orthonormal basis. At a qualifying time $T$,

$$p_i=\|P_i W(T)\|_2^2\ \ge a_i$$

because the complement commutes with the probe and $\|V_i\|_\infty=1$. We never have to equate a particular probe to the entire operator weight.

**Time order.** For any candidate $T$, evolve the operator from $W$ under the commutator generator $i[H(T-u),\cdot]$ in auxiliary time $0\le u\le T$. This ends at $U(T)^\dagger W U(T)$ by reverse order of conjugations. The estimates hold uniformly in $T$. The operator norm stays at most one.

**Size.** Put $S=\sum_i P_i$ and $Q_e$ the projector onto strings touching $e$. The self-adjoint Liouvillian $L_e=[J_eH_e,\cdot]$ has norm at most $2w_e$ and is supported on $Q_e$ in operator space. Only the size on $e$ enters $[L_e,S]$. Centering a diagonal observable of spectral range $r$ gives commutator norm at most $r\|L_e\|$. Thus

$$
 |\partial_u\langle S\rangle|\le2k\sum_e w_e\langle Q_e\rangle\le2kg\langle S\rangle,\qquad
 T\ge \frac{\log(\sum_j a_j)}{2kg}.
$$

The initial size expectation is at most one. Here and below expectations use the evolving operator as a possibly subnormalized vector. Nonzero plateaux alone need not be uniformly large.

**Weighted levels.** Assign nonnegative labels $h_i$ with $h_s=0$. Let $F$ be diagonal, equal to the largest label touched by a string, zero for the identity. Define $\ell_e=\min_{i\in e}h_i$, $r_e=\max_{i\in e}h_i$ and

$$
 B(h)=\max_{x\in\{h_i\}}\ \sum_{e:\ell_e\le x\le r_e} w_e(r_e-\ell_e).
$$

Then for every label choice,

$$
 T\ge\frac{\max_j a_j h_j}{2B(h)}.
$$

Indeed a nonzero transition of $L_e$ touches $e$ on both sides and leaves the exterior string unchanged. If the exterior maximum exceeds $r_e$, $F$ cannot change. On all remaining blocks its range is at most $r_e-\ell_e$. Thus the commutator is supported on the **level interval projector** $1_{[\ell_e,r_e]}(F)$ with norm at most $2w_e(r_e-\ell_e)$. Summing the expectation bounds costs at most $2B(h)$ since the projectors are simultaneously diagonal. Initially $F=0$ on the source. At the target time $\langle F\rangle\ge a_jh_j$. A positive numerator with zero denominator means no such time.

For layers with edges only within one layer or between consecutive layers, let $c_i$ be the sum of weights across interface $i$. Use increments $1/c_i$. Each label receives at most two unit contributions, so crossing the layers costs at least $(a_j/4)\sum_i1/c_i$. Components between successive bridge edges may contain arbitrary complicated interactions. This is stronger than checking the weakest edge alone.

For unrestricted graphs one also has the ordinary unweighted distance obstruction $T=\Omega(d(s,j)/g)$ at fixed $k$ and constant $a_j$. To see this, keep the interaction picture for terms wholly outside a current support and iterate the usual single-support commutator inequality. Explicitly, for a support $X$ take the supremum of the evolved commutator norm divided by the initial norm. In physical time the derivative for an initial $A_X$ involves only $e$ meeting $X$. Jacobi splits it into a homogeneous unitary rotation by the evolved touching terms and a source bounded by twice $\|A_X\|$ times the sum of the evolved term commutators. The iteration therefore gives $2\sum_{m\ge d}(2kgt)^m/m!$ for disjoint singleton endpoints: successive edges must intersect and the sum of next weights is at most $kg$. At $2kgt\le d/(2e)$ this is exponentially small in $d$. For bounded $d$ the first-term small-time estimate suffices.

**A parallel cut.** Remove the cross-cut Hamiltonian $K$ separating source and target. The cut evolution has zero commutator at the target. Variation of constants and $\|[K,W_{\rm cut}]\|_2\le2\|K\|_2$ give

$$
 \sqrt{(1-\epsilon)b_j}\ \le 4\int_0^T\|K(t)\|_2 dt.
$$

Local terms can be absorbed into the two sides. For a simple two-body graph subtract the single-side and scalar components of each crossing term by orthogonal projection onto its two-site traceless part. The resulting crossing terms are pairwise Hilbert–Schmidt orthogonal, each of norm at most its original operator bound. Thus the time costs $\Omega(1/\sqrt{\sum_{\rm cut}w_e^2})$ for an order-one endpoint. With overlapping higher-body terms one uses the actual norm or its Gram bound.

## Matching networks

**Tree.** Label every vertex on a chosen root-to-target path by cumulative inverse strength, assigning all branches the attachment label. The layer result lower-bounds the time by a constant times the weighted radius $R$ for a farthest target of order-one plateau. For the upper bound use one qubit per site, $W=(X_s+Z_s)/\sqrt2$, probes $Z_j$, and edge axes $Z_p X_c$ directed from parent to child. In **operator order** start each outgoing gate when its parent has been reached, running it at strength $w_e$ for $\pi/(4w_e)$. Siblings commute. Edges still active elsewhere commute with a newly enabled gate because they are disjoint or siblings. The $Z_s$ component stays fixed. Conjugating the transverse component through a completed gate toggles $X,Y$ at its parent and creates an $X$ at the child, up to sign. The final transverse Pauli string flips every site. All $C_j=2$ by time $\pi R/4$.

Schedule these pulses in reversed physical time order within that interval. For the subsequent physical tail one may keep a source $Z_s$ field and any terms away from the source. The field merely rotates the two possible initial transverse components, whose orthogonal images both flip all targets. Hence all late values remain 2. Turning the couplings off is also allowed. This is simultaneous relaxation according to the specified OTOCs. It makes no claim of Haar mixing or entanglement scrambling.

**Consequences.** Use a shortest-path tree for the upper bound on any graph. At bounded degree with order-one comparable weights the ordinary distance bound matches. On a balanced binary tree with depth $D=\Theta(\log N)$, unit edges give logarithmic time. A single root-child bridge of weight $1/f(N)$ and otherwise unit edges gives $\Theta(\log N+f(N))$. Taking $f=(\log N)^p$ for $p>1$, $N^\alpha$ for $0<\alpha<1$, or $N$ gives the other three regimes. With weights $(1+i)^{-p}$ at depth $i$ the time is $\Theta((\log N)^{1+p})$. Bounded on-site spectators can keep a nonvanishing local norm scale if necessary. For an explicit random law multiply each available amplitude by an independent uniform variable in $[1/2,1]$ and schedule each gate for its calibrated duration. Every sample has the same asymptotic classification. Random uncalibrated drives need not have this law.

**Many weak links.** Grow a balanced tree on $m$ sites and add one last site $v$ connected to the tree by strengths $u_i$ with bounded sum. First spread over the tree in operator order, then apply all $Z_i X_v$ together. The transverse string anticommutes with each generator, the generators commute, and distinct subsets give orthogonal strings. The parity of the number of chosen sine factors determines whether $v$ flips. Therefore

$$ C_i=2\ (i\ne v),\qquad C_v=1-\prod_i\cos(4u_i t).$$

Stop at product $1/2$, then hold as above. This occurs in $O(1/\|u\|_2)$ since $\cos x\le e^{-x^2/2}$ up to the first zero, which itself suffices if reached earlier. The size and cut bounds match the upper cost $\Theta(\log m+1/\|u\|_2)$. Equal links $1/m$ give a square-root time despite a constant summed cut strength. Here the final interaction graph is simple with a distinct edge per link.

## Static interactions

A useful additional sufficient condition concerns the spectrum of the commutator generator. It also states exactly what a graph estimate misses. Group $W=\sum_\lambda W_\lambda$ by distinct energy differences. Put $B_{j\lambda}=[W_\lambda,V_j]$ and

$$
 b_j=\sum_\lambda\|B_{j\lambda}\|_2^2,\qquad
 M_j=\sum_{\lambda\ne\mu}\langle B_{j\mu},B_{j\lambda}\rangle\,\delta_{\lambda-\mu}.
$$

We use the infinite-time Cesàro value for finite autonomous systems. At a given time the necessary and sufficient simultaneous condition is $|\int e^{itx}dM_j|\le\epsilon b_j$ for all $j$, before recurrence. For a checkable sufficient bound, smooth each signed spectral measure by a centered Gaussian of width $1/T$. If the smoothed density has derivative of $L^1$ norm at most $\epsilon b_j T e^{-2}$ for every target, integration by parts and the Gaussian Fourier multiplier imply the condition on the entire interval $[T,2T]$. In particular, with order-one plateaux and bounded incident strength this at $T=O(\log N)$ suffices for static fast scrambling. This is a spectral condition on the actual local terms. It need not follow from expansion. The following static example instead evaluates the dynamics directly.

### Autonomous propagation with a genuine plateau interval

Fix a small tolerance and choose a sufficiently large **constant** integer $b$. Put $b$ qubits at each of $N$ sites and order the $M=bN$ qubits along a snake that runs through all sites in order, back in reverse and so on. Label the first pass $1,\ldots,N$. Use

$$
 H=\tfrac12\sum_{r=1}^{M-1}Y_r X_{r+1},\quad W=X_1,\quad V_j=X_j\quad(1\le j\le N).
$$

Consecutive qubits are on the same site or adjacent sites. Group all terms on the same physical bond into one normalized interaction with weight its norm. These weights and the per-site sum are bounded by constants independent of $N$, with each intersite weight bounded below by a constant. Same-site turns are local fields.

The strings $\gamma_r=Z_1\cdots Z_{r-1}X_r$ form an orthonormal invariant subspace for the commutator generator, since $i\gamma_r\gamma_{r+1}=Y_r X_{r+1}$. Up to diagonal phases its matrix is unit hopping on an open length-$M$ path. If $p_r(t)$ is the transition probability from 1, then $C_j=4\sum_{r>j}p_r$. The sine eigenvectors with distinct eigenvalues $2\cos(\pi l/(M+1))$ give time-averaged weight $1/(M+1)$ at interior sites and $3/[2(M+1)]$ at each end (sum the squared sine products). Thus $b_j=4[1-(j+1/2)/(M+1)]$ on the first pass.

For the semi-infinite path the image solution gives amplitude of modulus $|J_{r-1}(2t)+J_{r+1}(2t)|=(r/t)|J_r(2t)|$. This follows by antisymmetrizing the whole-line Fourier kernel at site zero. Parseval yields $\sum_r J_r(2t)^2=1$ over all integer $r$. Hence the cumulative first-pass weight is at most $(N/t)^2$. Truncating to $M$ changes the evolved vector by at most $2\sum_{q\ge M}(2t)^q/q!$, since all shorter Taylor walks agree. Choose $A$ large for the tolerance, then $b>8e A$ large enough that $1/b$ is also small. Throughout $[AN,2AN]$ all fractional errors are at most $(A^{-2}+1/b+o(1))/(1-1/b)$, with an exponentially small boundary correction. There is a linear-duration interval before a return. The last physical target and the distance bound give the matching $\Theta(N)$ lower bound.

### Same static graph, arbitrary delay

Add one passive qubit per physical site. For every grouped normalized term $H_e$ use

$$ H_e^{(s)}=sH_e\otimes I+(1-s) I\otimes D_e,\qquad 0<s\le1,$$

where $D_e$ is a passive Pauli product with spectrum $\{\pm1\}$ on the same support. Both summands act on disjoint factors and the passive sign can match an eigenvalue of modulus one. The term norm is exactly one, with exactly the old weight. For intersite bonds both parts are genuine bond interactions. All active OTOCs equal their original values at $st$, and their plateaux are unchanged. Thus $t_*=\Theta(N/s)$ for the path construction. More generally the identical argument dilates any attainable static timescale without changing the weighted graph. Even the ratios of active graph weights relative to one another stay fixed. This obstruction uses neither idle times nor reversals. The freedom to choose microscopic axes and strengths inside a normalized local term is essential. Extra assumptions such as a specified ensemble or uniform mixing of all local factors could exclude this example.

## Context and limits

Background includes the [scrambling tutorial](https://arxiv.org/abs/2202.07060), [sparse-graph work](https://arxiv.org/abs/1805.08215), [irreducible-path bounds](https://arxiv.org/abs/1905.03682), [weak links in disordered chains](https://arxiv.org/abs/2208.05509), [Frobenius light cones](https://arxiv.org/abs/2105.09960), [thermal bounds](https://arxiv.org/abs/2611.20958) and the [distinction from entanglement](https://arxiv.org/abs/1906.02219). The layer variational bound, matching weighted constructions and static comparison address simultaneous specified probes. No typical scaling is assigned in the absence of a probability law. A classification of the optimal static Hamiltonian on every graph or generic chaos for a given random ensemble would ask more than these bounds.
