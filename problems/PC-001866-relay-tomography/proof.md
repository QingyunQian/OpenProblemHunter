# Reading out a distribution of interacting shear instabilities

## A cooperative rearrangement

Consider a dilute population of pairs of bistable inclusions, with zero-strain displacements on disjoint particle cores. A switched pair changes the reference-subtracted squared displacement per particle by a positive weight. Put the weights in a density $f(h,d)$ on $0<h<d<H$. Pair members have states $s_i=\pm1$, local fields $\gamma+J s_j$, and switch up at upper field thresholds $(h-J,h-J+\eta)$ and down at lower thresholds $(-d+J-\eta,-d+J)$. Take $0<\eta<2J<h+d$. Parameters can be fixed fractions of $h+d$.

Under monotone loading from both down, site 1 goes at $h$ and pushes site 2 through its threshold. On unloading from both up, site 2 goes at $-d$ and triggers site 1. Neither avalanche can reverse at the same strain. The second flip in each avalanche requires the interaction. This gives a metastable reduced model below yield. Inter-pair fields are neglected. It neither assumes dissipationless motion on return nor requires diffusion of the cores.

## Readout identity

Use cycles $0,A,-A,0$ on fresh clones, ignoring equality sets of zero weight. In the triangle $h<d$ a cycle *writes* one on $h<A<d$, writes zero on $d<A$, and preserves the rest. Hence any word of cycles is idempotent as a map on synchronized pairs. Repetition continues to exercise the low-threshold pairs even when the endpoint never changes. Start with a negative saturating preparation or train from all down.

Let $D_A(B)$ be the mean squared change from the endpoint trained at $A$ to the endpoint after a single test $B$. For $0<B<A<H$ one obtains
$$D_A(B)=\int_0^B dh\int_B^A f(h,d)\,dd,\qquad
\partial_B\partial_A D_A(B)=f(B,A).$$
For $A<B$ one instead obtains
$$ D_A(B)=\int_0^A dh\int_A^B f(h,d)\,dd+
\int_A^B dh\int_B^H f(h,d)\,dd.$$
These follow by taking the symmetric difference of the up sets. The first formula is independent of initial states outside the trained region. Four measured values with the entire read interval below the train interval estimate an entire rectangular bin mass by inclusion and exclusion, with no differentiation. Therefore negative bin mass, beyond measurement error, falsifies this model. Lower-side single-memory measurements suffice to predict the upper side and the full multicycle protocol, including any distribution of positive readout weights correlated with the thresholds. This prediction requires the saturated initial convention for untrained cells.

## Multiple memories

For repeated training at $A_1>\cdots>A_k>0$, put $A_{k+1}=0$. In $A_{j+1}<h<A_j$ the final state is one exactly when $d>A_j$. For $h>A_1$ it is zero. This is a staircase with persistent corners. If $s(h,d)$ is that state, a read gives
$$D(B)=\int_{h<B<d}(1-s) f+\int_{h<d<B}s f.$$
For continuous $f$ the jump in the derivative from left to right at $B=A_j$ equals
$$\int_{A_j}^{A_{j-1}} f(A_j,d)\,dd+
2\int_{A_{j+1}}^{A_j} f(h,A_j)\,dh,\qquad A_0=H.$$
Indeed the moving vertical face contributes the loss of the old up set and the horizontal face switches its integrand from $-f$ to $+f$ in that strip. All jumps are strictly positive for positive density. For one amplitude there is a zero at the match, negative left slope and positive right slope. For several amplitudes the last has a zero, while the others need only be kinks. Training small then large erases the small corner. Finite samples show steps instead, stable to perturbations smaller than their margins from the prescribed extrema and the avalanche margins.

Earlier interacting hysteron work already explains multiple memories qualitatively. The test proposed here is quantitative and restricted to the cooperative-pair subclass. It does not claim a unique microscopic explanation.

## A bound for interactions between different pairs

For a finite population, add a field to each site from all other pairs with absolute value bounded by K (for instance, signed couplings with absolute row sums bounded by K). Assume $h,d>K$ and $2K<\min(\eta,2J-\eta)$ in every pair, and use quasistatic relaxation with each triggered avalanche completed before further driving. From both down, the first switch cannot occur before $h-K$ and must occur by $h+K$. The second cannot precede the first since $\eta>2K$, and cannot resist after it since $2J-\eta>2K$. Both stay up under further positive strain, even allowing a change of all external signs. The reversed argument holds in $[-d-K,-d+K]$. Thus during either half of a cycle pairs can only move in one direction and finite cascades terminate. Ties among different pairs need no prescribed ordering for the following bound.

For all amplitudes in a protocol, including the test, mark a pair if its h or d lies within K of **any distinct** amplitude. All unmarked pairs follow the exact uncoupled endpoint rule, independent of the marked dynamics. The absolute error in the predicted readout is therefore at most the total weight of marked pairs, uniformly in the number of repetitions. This uses additive displacement weights for completed avalanches. With zero marked weight even a connected signed interaction network has the same discrete memory readouts. With nonzero marked weight the four-corner bin error is bounded by the sum of the four corresponding bounds. There is no assertion that differential inversion remains stable in the limit of vanishing bin width at fixed K.
