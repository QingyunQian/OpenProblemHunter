# Pointed spectral reconstruction at a distinguished preparation time

Time translation preserves the spectral weights. Reapplying the rule after time s transports the factorization by exp(−iHs), resetting the inferred packets and register states in that frame. The displayed trajectories use the original frame. A single diagonal ray at the inflection point of 2 sin k has zero second derivative there, while the inverse mass used for the metric comes from the band minimum. The ray therefore cannot identify the metric. The copied center bits encode the initial configuration and do not follow the moving packets.

I use the existential quantifier and the quotient by symmetries in PC-2557. I give a **single rule** with a uniqueness theorem and arbitrarily large finite examples. It is extremely nongeneric, requires an initial time and exact real data, and makes no claim that our universe belongs to this class. There are no spatial coordinates, target dimension, factor count, factor sizes, or required entropies in the rule.

## 1. Inverse problem on arbitrary graphs

Subtract the trace mean and divide by the rms eigenvalue. Use the same normalization on candidates. A candidate before normalization has the form
$$
H(t)=A+tB,\quad t=\pi,\quad A=\sum_i a_i(n_i-(q_i-1)/2),\quad
\sum a_i(q_i-1)=1.
$$
The $q_i\ge2$ are arbitrary integers with product the observed dimension. The $n_i$ have levels $0,\ldots,q_i-1$. The ordered positive $a_i$ are normalized distinct square roots of primes (a common positive factor). $B$ contains any rational pair couplings $V_{ij}Z_iZ_j$ with $Z_i=2n_i-(q_i-1)$ and any exchange edges of weights $J_{ij}\ge0$ rational. For $i<j$ the matrix element moving a 1 from $i$ to the empty site $j$ is $i_{\rm imag}J_{ij}$, with conjugate reverse element. These terms act as zero on the other local levels. The initial vector in this representation has nonnegative real algebraic entries, with arbitrary correlations. This is a restrictive phase convention and state promise. It does not specify a product state.

Search this countable class for agreement of the normalized spectral moments and state moments through the Hilbert dimension. Use exact data (equivalently symbolic inputs in the real algebraic closure of $\mathbb Q(\pi)$ on the promise class). Fixing $\pi$ is a way to use a transcendental number in a dimensionless model, with no digits encoding a particular graph. No varying-H experiments are needed. As usual for promise problems the search need not halt on general unpromised inputs.

**Uniqueness.** Let $r(t)^2={\rm tr}(H(t)^2)/D$, $D=\dim\mathcal H$. It is $r(0)^2+t^2{\rm tr}(B^2)/D$ by centering and orthogonality. Two successful candidates agree as analytic families of normalized moments back to $t=0$: each difference satisfies an algebraic relation over algebraic rational functions, and a nonzero algebraic function cannot have a regular zero at a transcendental point (clear denominators in its minimal relation with nonzero constant term). The positive rms root is regular on the real axis. Characteristic polynomials follow by Newton identities.

1. The $t=0$ spectrum is simple by independence of distinct prime radicals over the rationals (flip their signs in the multiquadratic field). Its range is $1/r(0)$. Subtract the bottom energy and restore scale. The indecomposable nonzero elements under addition of two elements of this finite set are exactly the $a_i$. The largest multiple present fixes $q_i-1$. Every level now has a unique digit label. This recovers the tensor sizes rather than assuming binary factors or a factor count.
2. Follow the normalized eigenvalues analytically near zero. The vacuum is an exact eigenvector and its unscaled eigenvalue is $-1/2+bt$. The derivative at zero of its normalized eigenvalue gives $b/r(0)$. Its full germ now gives $r(t)$ by division. Restore all eigenvalues to unnormalized units. Their first derivatives give every diagonal entry of $B$. Projecting on the orthogonal functions $Z_i Z_j$ gives the interaction strengths.
3. For the singleton $i$ the **coefficient** of $t^2$ is
$$
\sum_{j\ne i}J_{ij}^2/(a_i-a_j).
$$
This follows by solving the first-order eigenvector equation, since the only off-diagonal exits are singleton hops. For each fixed $i$ the reciprocals are rationally independent: remove the common normalization and rationalize each denominator. Each other prime radical occurs in just one summand. Thus the nonnegative rational hopping weights and all absent edges are uniquely determined.
4. The state moments at zero determine all configuration probabilities by Vandermonde inversion. The phase promise fixes the state. At $\pi$ simplicity follows from the nonzero polynomial discriminant. Map the recovered energy basis to the input energy basis, aligning the state projections. Different choices on unused levels are exactly unitaries fixing $H$ and the initial ray. Pull back the local matrix algebras by this map. This proves uniqueness up to the permitted symmetries, including for all time-evolved observations. Different preparation phases outside the promise need not be recoverable.

This answers a different uniqueness question from forbidding any ambiguity even under the commutant. See [Stoica](https://arxiv.org/abs/2102.08620) and the [preferred-structures discussion](https://arxiv.org/abs/2512.07468). The substantive selection here is the inverse theorem, not a canonical tie-break between isospectral geometries.

## 2. Geometry and system rule

Use connected exchange components as mobile species, stationary vertices with mobile neighbors as centers, and stationary leaves coupled only to a center as its environment. Associate each mobile vertex to its unique center by a nonzero diagonal interaction. On examples below this partitions all vertices and the exchange layers induce the same cell graph. Fail if these tests conflict. The center and local mobile components comprise the system. Use the center occupation as the record pointer (it is conserved and monitored by its leaves).

In each layer make a cell coordinate for every Cartesian path factor of its hopping graph. This rule can be implemented without a graph factorization theorem: group opposite edges of four-cycles and also incident edges not in a common square, taking transitive closure. On a product of nontrivial paths this groups exactly parallel axes. Deleting each class leaves a chain of slices in the quotient. Their integer indices specify the coordinates up to reflections and permutations. Check the reconstructed product. Use the Euclidean metric at scales above a cell for equal hopping weights.

This is also a response-correlation construction. At infinite temperature the normalized trace correlation of occupations at distinct mobile sites, centered by subtracting the product of means, has quadratic coefficient $(\pi J_{ij})^2/4$ for binary sites in unnormalized time units. Expand the trace in transition probabilities: the two initial occupations differ with probability $1/2$ and a direct exchange has probability $(\pi J_{ij}t_{\rm phys})^2$ at leading order. Only the orientation with the initial source occupied contributes to the cross term. Each layer's displacement covariance at short times is therefore isotropic in these coordinates in the bulk. A gauge transform moves the uniform hopping band to $-2\sum_\ell\cos k_\ell$ in hopping units, giving the same Euclidean inverse mass near the minimum. The rule can return any dimension.

## 3. A sequence with actual records and moving objects

Use binary examples, one center per site of a large product of three paths. Associate $m$ independent mobile copies with corresponding sites, with a common hopping $J$. Order their prime labels to increase along every positive axis (a finite partial order). Use weak nonzero rational center-to-mobile couplings, and give each center $b$ blocks of $l$ stationary environment leaves. In units of $\pi J$ choose center-leaf couplings $2^{-j-1}$ for $j=1,\ldots,l$ in each block. The centered field has norm at most $1/(2\pi J)$ in these units. For any finite time horizon $T$ choose $J$ large and the sum of normalized weak coupling magnitudes small enough that the norm error on states is at most $\epsilon$ throughout, by Duhamel. This can be done *after* choosing system size. No interaction joins distant cells.

Prepare two different center patterns in superposition with nonnegative algebraic amplitudes. Correlate them with different starting locations of a cloud consisting of one packet per mobile copy. Initialize all leaves in $|+\rangle$. The two patterns can differ on a large block, labeling the object location redundantly. For a differing center the overlap of one environment block at time $s$ in hopping units has modulus
$$
\left|\prod_{j=1}^l\cos(s/2^j)\right|
=\left|{\sin s\over 2^l\sin(s/2^l)}\right|\le {\pi\over2s},
\quad 0<s\le 2^{l-1}.
$$
The formula follows by doubling the sine. The leaf fields commute and cancel in the overlap. For $2\pi\le s\le T\le2^{l-1}$ tracing even $b'$ unobserved blocks suppresses the off-diagonal trace norm by at least the factor $4^{-b'}$. Occupations persist exactly. Any one surviving block distinguishes the alternatives with equal-prior error at most $(\pi/2s)^2/2$ by binary pure-state discrimination. Thus these are robust, multiply accessible records for the entire chosen window. To include many macroscopic branches one can use more patterns with the same pairwise argument.

Here is a transport test independent of geometry recovery. In each direction take a normalized packet proportional to $\cos(\pi x/(2w))$ on integer $|x|<w$, zero elsewhere, centered about the chosen start. These amplitudes are algebraic. In the bulk, before the small perturbation, the dispersion in the original phase convention is $2\sum\sin k_\ell$. Hence
$$
X_\ell(s)=X_\ell+2s\cos k_\ell,\qquad
\|(X_\ell(s)-x_{\ell,0}-2s)\psi\|\le w+\pi s/w .
$$
Indeed $\|(e^{ik}-1)\psi\|^2=2(1-\cos(\pi/(2w)))$ by the discrete sine eigenvector formula. Apply $|1-\cos k|\le|1-e^{ik}|$. The infinite-lattice estimate applies to probabilities in finite boxes up to arbitrarily small error: place the boundary at least $d$ steps beyond the support and bound the difference of expansions by $2\sum_{n\ge d}(6T)^n/n!$. Choose $T=w^2$ and let $w$ grow. Chebyshev bounds the mass outside radius $w^{3/2}$ about the straight ray by $O(1/w)$ uniformly. The fraction outside concentrates for independent copies, and all probability estimates change by at most twice the norm errors. Thus a many-constituent density peak moves many of its own widths on a geodesic of the correlation metric. Different starts may be much farther apart than their widths. Taking more separated packets in disjoint groups of layers gives multiple objects. These are freely moving clouds, not bound organisms or a mechanism for forming them.

The same invariant prescription produces lower- and higher-dimensional examples when the input graph changes. Its special arithmetic and state promises are essential to the proof. It does not establish stable recovery at finite precision, recovery at arbitrary choices of initial time, or a typicality claim for realistic cosmology.
