# A two-collar flux threshold and a low-temperature bound for the four-dimensional clock Gibbs state

The low-temperature proof deletes connected currents in the closed ensemble, controls the conditioning cost by positivity of the clock Fourier coefficients, and gives deterministic fillings visible to each collar separately.

[König and Pastawski, Sec. IV](https://arxiv.org/pdf/1310.1037) use uncertainty, separated logical representatives and disjoint causal cones. [De Roeck, Lucas and Vandenbosch, Remark on ground-state preparation with shared randomness](https://arxiv.org/pdf/2612.17064) apply the obstruction to periodic toric codes. Those principles underlie the preparation argument here. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10017#issuecomment-8116987130).

Here is a sufficient condition on **one classical clock-current ensemble**. It uses a constant success margin, allows electrically charged paths across the whole sample, and does not require an efficient decoder. It applies to composite as well as prime $q$.

Use a primal coordinate two-torus in directions 1,2 and a parallel translate by $\lfloor L/2\rfloor$ in direction 3. Take a dual torus in directions 3,4 and its translate by the same distance in direction 1. Surround each with a collar of radius $\lfloor L/12\rfloor$. Same-type collars are disjoint, opposite types intersect. Include a syndrome check in a collar only if its support is inside it. Round dual cells in the translated lattice in the same way.

## A classical test

Let $b$ be the exponents of the cube checks $B$. Sample
$$
 \mathbb P(b)\ \propto\
 {\bf1}_{b\in\operatorname{im}d_2}\,
 \exp\!\left(\beta\sum_c\cos(2\pi b_c/q)\right),
$$
where $d_2$ is the cellular coboundary mod $q$. The image condition includes the global constraints. Let $a_1,a_2$ be the two primal collar views of $b$ and $s$ its oriented sum through a fixed primal three-chain between the tori. Define
$$
 p_L=\max_{f,g}\Pr[s=f(a_1)-g(a_2)] . \tag{1}
$$
Both functions take values mod $q$. Neither sees the other view. For a direct finite test tabulate $W_{uvr}=\Pr(a_1=u,a_2=v,s=r)$. It suffices to enumerate one table of offsets,
$$
 p_L=\max_g\sum_u\max_j\sum_v W_{uv,j-g(v)} .
$$
Any proposed $g$ gives a lower bound. The oracle with both views, $\sum_{uv}\max_r W_{uvr}$, is only an **upper** bound. The distinction matters because the light-cone argument needs separate operators.

**Threshold.** Every state of the trivial preparation form in the question, with twice its circuit light-cone radius less than the same-type collar gap, has trace distance from the clock Gibbs state at least
$$
 \left[p_L-\frac{q+1}{2q}\right]_+ .
$$
In particular $\liminf_L p_L>(q+1)/(2q)$ implies the requested topological order. At $q=5$ the target probability is 0.6. One does not need success approaching one, or to recover a whole error configuration.

## Proof

Use the oriented logical clock membranes $Z_i$ and dual shift membranes $X_i$, $i=1,2$, with unit intersection number. All commute with all checks. Choose the chain orientation so $Z_1 Z_2^\dagger=\prod_c B_c^{S_c}$ where $S$ is the intervening chain. This is just cancellation of interior plaquettes. The joint thermal distribution of cube checks is exactly the one above. In the plaquette clock basis the diagonal entries of the exponential of the edge-check part are constant: expansion in products of shifts gives zero on the diagonal except for net identity shifts. Every admissible $b$ has the same number of preimages because $d_2$ is a finite-group homomorphism. This proof requires no division over a field. Duality on the hypercubic torus gives the same law for the edge-check test on dual collars, up to orientation and permutation of directions.

With $\omega=\exp(2\pi i/q)$ set
$U_1=Z_1\omega^{-f(a_1)}$, $U_2=Z_2\omega^{-g(a_2)}$
by check functional calculus. Construct $V_1,V_2$ the same way from $X_i$ and the dual test. The equality projectors $E_U,E_V$ for the two same-kind measurements each have Gibbs expectation $p_L$. No simultaneous measurement of the two kinds is needed. At each index
$U_i V_i=\omega V_i U_i$ and both have order $q$, since all dressing functions commute with the logicals and one another.

For any state let $p,r$ be the two outcome laws of a Weyl pair of this kind. Then
$$
 \|p\|_2^2+\|r\|_2^2\le1+1/q. \tag{2}
$$
Indeed $V$ cycles the $U$ eigenspaces and $V^q=1$. Transport a basis around the cycle to identify a single $q$-level factor times multiplicity. On that factor the nonidentity powers of the two operators form disjoint Hilbert-Schmidt orthogonal families, also orthogonal to identity. The sum of squares of their expectations is at most $q\,\mathrm{tr}(\rho_q^2)-1\le q-1$. Discrete Parseval gives (2).

Condition on a product-basis configuration of the classical preparation including ancillas. The input is now a product state. The two $U$ measurements have disjoint backwards cones, hence their matching probability is the dot product $p_1\cdot p_2$ of the marginal laws. The same holds for $V$. Summing and using $2p_1\cdot p_2\le\|p_1\|^2+\|p_2\|^2$ twice gives $\langle E_U+E_V\rangle\le1+1/q$ by (2). Averaging preserves this inequality for arbitrary classical correlations. The effect $(E_U+E_V)/2$ proves the trace-distance claim with the half trace norm convention. This argument does not assume a short classical correlation length or a cost bound for measuring a collar.

## A nonzero-temperature interval for the exact weights

For fixed $q\ge2$ write
$$
 \Delta_q=1-\cos(2\pi/q),\qquad
 t=64(q-1)e^{-\beta\Delta_q},\qquad m=\lfloor L/1000\rfloor .
$$
For all sufficiently large L and $t<1$,
$$
 p_L\ \ge\ 1-q^4 L^4\,t^m/(1-t).
$$
Thus every fixed $\beta>\log(64(q-1))/\Delta_q$ works in the normalization of (1). This is a sufficient low-temperature bound with no estimate of the critical point.

**Controlling the global constraint.** Under cellular duality a cube syndrome is a dual one-current. First allow all divergence-free currents $Z$ and weight them by the product of $w(j)=\exp[\beta(\cos(2\pi j/q)-1)]$ over dual edges. The required law conditions this on boundaries $B\subset Z$. Indeed $\operatorname{im} d_2$ is dual to $B$, and $Z/B$ has cardinality $q^4$ by the first homology of the four-torus (the four coordinate windings modulo q). The zero sector has probability at least $q^{-4}$. To see this, expand
$$
 w(j)=e^{-\beta}\sum_{a,b\ge0}
  \frac{(\beta/2)^{a+b}}{a!b!}\omega^{(a-b)j}.
$$
The product has nonnegative Fourier coefficients. Summing over a coset $z+B$ kills characters nontrivial on $B$ and multiplies each surviving nonnegative coefficient by $|B|$ times a phase. The sum is maximized at $z=0$. This conditioning argument permits deletion of even a winding component in the auxiliary ensemble.

**Large components.** Use vertex connectivity of the nonzero dual edges. Each component is separately divergence-free. For a specified labeled component of $n$ edges, deleting it is injective on configurations containing it, preserves closure and removes a weight factor at most $e^{-\beta\Delta_q n}$. There are at most $L^4 8^{2n}$ connected supports, since doubling each edge admits an Euler tour and each step has at most eight directions. Each support has at most $(q-1)^n$ nonzero labelings after orienting the edges once. Sum the geometric series and condition as above. Except with probability at most $q^4 L^4 t^m/(1-t)$ every component has fewer than m edges.

**Separate offsets.** On that event a component lifts to a box in the covering lattice with side lengths at most m. Use a deterministic root (lexicographically least vertex on the torus), lift along connected paths and take the coordinate bounding box. No path ambiguity from winding is possible with this many edges. The cell box is contractible, so the current bounds a dual plaquette chain there, also over composite q. Choose a deterministic filling, for example the lexicographically first solution of the finite boundary equations in that box. Its primal cochain $h_C$ obeys $d h_C=b_C$ with consistent orientation. The sum of the cochains is a primitive of b. By the cellular Stokes identity the slab flux is the difference of its evaluations on the two boundary tori.

Each collar computes **its own** sum of these evaluations. It need only examine components beginning within graph distance $10m$ of its torus. Indeed every point of a lifted box is within $4m$ steps of the root, up to a fixed dual-cell offset. Such components and every incident edge are fully visible in the collar of radius $\lfloor L/12\rfloor$ for sufficiently large L, even allowing for the check support. A collar follows each once, fills by the same prescription and sums its signed contribution. Define an arbitrary fallback if a search meets the view boundary or detects a large component. On the good event no fallback is needed and no omitted component contributes. The resulting two separate functions in (1) succeed simultaneously, proving the claim.

This argument does not bound the optimal two-view probability once the dilute estimate fails. In particular the intermediate-temperature window in the question is unresolved.

## What percolation cannot decide by itself

As a check take a dual pair of oppositely oriented unit winding lines in direction 4, separated in direction 1, with identical direction-4 coordinate parametrization and identical direction-3 position. Their difference bounds a strip and hence is an admissible dual current. Randomly translate the pair. The primal slab in directions 1,2,3 either counts both crossings with opposite signs or neither. Thus $s=0$ always despite paths of diameter proportional to $L$. Independently take the dual construction for the other syndrome. Such joint sectors exist by applying clock and shift errors to a code state. Any mixture of these sectors passes both tests perfectly. This illustrative mixture does not have the finite-temperature Boltzmann weights.

For the actual intermediate regime (1) still needs a thermodynamic estimate. Its failure alone would not construct a trivialization. The reduction addresses [the 4D memory question](https://arxiv.org/abs/1603.07805) separately from dilute-regime arguments such as [the qubit preparation result](https://arxiv.org/abs/2612.17064).
