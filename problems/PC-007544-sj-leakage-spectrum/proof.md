# What a small causal propagator mode contributes

Here is an intrinsic test for a **specified free algebra**, and a limitation on any interpretation of it as a mandatory continuum cutoff. It works on individual sprinklings without coordinates. Use natural logarithms.

Write $D=\Delta$, $G=\sqrt{-D^2}$, so $2W=G+iD$. Quotient global nulls. In real coordinates $u=G^{1/2}f$ for smeared sources, $J=G^{-1/2}DG^{-1/2}$ is orthogonal and skew with $J^2=-1$. For region inclusion $E$ let $P$ be the Euclidean projector onto $\mathrm{ran}(G^{1/2}E)$. Compute
$$B=(1-P)JP,\qquad B^*B|_P=I+(PJP)^2|_P.$$
The asterisk denotes real transpose. This is leakage into the orthogonal complement in **source** geometry, which need not be the span of the exterior elements. A real skew normal form for $PJP$ gives blocks of strength $0<r\le1$. Each block loses fraction $1-r^2$ of squared norm under compression. An unpaired or paired zero direction of positive covariance is a classical center, a singular pencil requiring a separate center prescription. It cannot simply be counted as a pure oscillator. Below take a nondegenerate region, or explicitly restrict to the orthogonal sum of its nonzero blocks.

In these coordinates the generalized eigenvalues solve $(1+iPJP)v=2\lambda iPJPv$. Thus each pair contributes
$$s(r)=(1+n)\log(1+n)-n\log n,\qquad n=(1/r-1)/2.$$
It vanishes exactly for a closed complex plane, and grows as $\log(1/r)+1-\log2$ at the other end. It measures mixing with the purifying algebra in the full pure SJ state. Small absolute eigenvalues of $D$ alone have no such meaning. For instance multiplying the retarded propagator by a positive scalar scales all eigenvalues and leaves $P,J$ unchanged. A nonzero global direction has a canonical partner and cannot be dropped while preserving the field commutators of all original smearings. For any discarded whole plane normalized to unit covariance metric, even its variance in $G$ units changes from one to zero. Exact nulls are redundant. Nonzero pure regional planes carry zero entropy but still have dynamics.

## A scaling test with no fitted cutoff

Let $F(t)$ count **pairs** with $r\le t$ and let $d$ count all noncentral pairs. Integrating $-s'$ gives exactly
$$ S=\int_0^1 F(t)\,\frac{\log[(1+t)/(1-t)]}{2t^2}\,dt.$$
In particular define
$$U=\sum_{r<1/2}\log(1/r)+\sum_{r\ge1/2}(1-r^2)\log[e/(1-r^2)] .$$
Then $cU\le S\le CU$ with positive absolute constants. Divide each summand into $s$ and use continuity and the positive finite endpoint ratios from the displayed entropy (at 1 the ratio is $1/4$). Hence $U=\Theta(\mathrm{area})$ is necessary and sufficient for an area law, with the desired logarithmic scale substituted in two dimensions. A positive density per element of blocks bounded away from one gives at least volume growth. It gives precisely volume growth when the first sum is $O(N)$ since $d\le N/2$. Merely counting modes misses the enhancement near a center. This is a test on the order-derived propagator, without evaluating entropy or assigning a continuum wavelength. It gives scaling conditions, not an ensemble theorem asserting every sprinkling sequence meets them.

For an explicit extensive example use disjoint four-chains with retarded matrix one strictly below the diagonal on each. On a block $G=(I-D^2)/\sqrt8$ by squaring and positivity. Restricting to its first two elements gives diagonal $4/\sqrt8$ and off-diagonal $2/\sqrt8$, hence $r=1/\sqrt{\det G_{\rm sub}}=\sqrt{2/3}$. Each copy contributes the same positive amount even if its propagator is arbitrarily small in absolute units. Isolated two-chains retained whole instead have $r=1$. These are finite causal orders illustrating the test, not a model for the typical diamond.

## Which question is intrinsic?

For a proposed double projection redo the construction after the global compression and then with $E$ composed with the chosen regional inclusion of retained tests. The difference of the two integrals is the entropy change. It need not equal a sum assigned to discarded global eigenvectors since $P$ itself changes. A change of overall propagator normalization would move an absolute spectral cutoff but leave the dimensionless compression spectrum unchanged. This observation is about conventions only. At fixed field normalization one cannot invoke this operation as a change of the same dynamics. It says nothing against a relative or count-based prescription. For a specified subspace of accessible probes, exact invisibility of discarded global spectral planes with projector $Q$ is equivalent to $QG^{1/2}f=0$ on that space, by the lost variance. For approximate invisibility one must choose a norm, family of probes and tolerance. Order and dynamics determine the algebraic verdict and scaling test. Whether a physically preferred prescription follows from further dynamical requirements remains open. Recovering continuum scaling by truncation can therefore coexist with genuine extra canonical pairs for the original free theory.

The script checks the square root, compression and integral on the example.

## What a trace calculation alone can decide

The earlier two-sided sum tests the same spectrum that sets the entropy. A coarser criterion uses only a single leakage trace plus a conditioning bound. For $d$ nonzero planes put $u_j=1-r_j^2$ and $Q=\sum u_j=\|B\|_F^2/2$, restricting the domain of $B$ to those planes. Suppose $r_j\ge r_0>0$ uniformly in system size. There are constants depending only on $r_0$ such that
$$
 cQ\le S\le C Q\log(ed/Q)
$$
with the zero case by continuity. Indeed $s(\sqrt{1-u})/[u\log(e/u)]$ has positive limit $1/4$ at zero and is continuous and positive up to $1-r_0^2$ for $0<r_0<1$. The lower bound uses $\log(e/u)\ge1$, the upper Jensen concavity. In particular, for $d=\Theta(N)$ this proves volume growth exactly when $Q=\Theta(N)$ in that conditioned class. An order-one average loss is then sufficient and necessary. A rank bound $\operatorname{rank}B=O(\mathcal A)$ gives $S=O(\mathcal A)$ under the same conditioning, because only half that many planes can have nonzero loss and each contribution is bounded. A matching trace lower bound gives a matching area lower bound. Without conditioning even one plane approaching a center exponentially fast can defeat a trace-only upper estimate.

For a fixed normalized free field one can also test *exact* preservation without a continuum limit. A nonempty spectral deletion of nonzero global planes changes the variance for at least one single-element source, since $\sum_i\|Q_{\rm del} G^{1/2}e_i\|^2=\operatorname{Tr}(Q_{\rm del}G)>0$. Thus it cannot preserve all the original labeled two-point functions. This does not rule out selecting a reduced algebra by an additional principle. The trace and rank conditions above are sufficient diagnostics in a restricted class. They have not been established for typical sprinkled diamonds or de Sitter slabs.
