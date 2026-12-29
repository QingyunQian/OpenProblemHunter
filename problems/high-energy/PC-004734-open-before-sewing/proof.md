# Recursion by opening edges before sewing

## Output and principle

Use the four-dimensional generalized-unitarity definition of the integrand. The algorithm produces a finite sum of routed local graphs in a specified representative, as well as diagrams for its cuts. Its amplitude inputs are lower-loop amplitudes or smaller trees. There is no input of loop numerators, known integrals, or fitted cut samples. A price for this construction is a potentially very large linear solve. It is not a single shift formula for a planar rational function.

The useful extra data are **unsewn**. When opening an internal line, initially give its two ends unrelated on-shell states, momenta and colour indices. In particular keep track of which momentum enters *each end of every remaining propagator* before imposing the forward equations. Do the linear reconstruction in this enlarged space. It is crucial that a polynomial in the momentum at a vertex is stored as such, even if a change of variables could rewrite it using conservation elsewhere. Two expressions that coincide only after sewing need not have the same opening.

Here is the precise convention for the output. Before integration, take local graphs with the usual identifications of dummy loop coordinates, and identify two sums if their **complete openings** below agree. In particular these sums have identical ordinary generalized cuts. The construction even matches the unsewn data of the perturbative graph expansion. A cut with remaining loops is valued in the corresponding lower-loop representation. This convention fixes how to compare partial cuts despite loop reparametrization and integrand gauge freedom. The physical test is four-dimensional cuts, as requested. No inference about terms invisible to these cuts in dimensional regularization is used.

## 1. The opening recursion

Strip the overall momentum delta function, coupling and common factors of $i$. Label external legs and work with generic complex momenta on every required branch. Include every connected cut pattern, with loops on a vertex and parallel lines permitted. A pattern says which cut ends occur on which connected piece of the opened amplitude, their pairing, and where each external leg lies. Use individually labelled and oriented cut lines. Put $L_v$ loops on each piece, so
$$
 L=\sum_v L_v+|E|-|V|+1 .
$$
Retain patterns realizable with cubic and quartic graphs. This is a finite enumeration, including every external permutation.

Write $\partial_e$ for the operation giving the two new labelled ends $e^+,e^-$. It selects the indicated connectedness, external allocation and loop orders. The amplitude recursion in these coordinates is
$$
 \begin{array}{ll}
 \partial_e {\cal I}_{L,n}={\cal I}_{L-1,n+2}(\ldots,e^+,e^-)
 &\text{if the opening stays connected},\\[2mm]
 \partial_e {\cal I}_{L,n}=
 {\cal I}_{L_1,|S|+1}(S,e^+)\otimes
 {\cal I}_{L_2,|S^c|+1}(S^c,e^-)
 &\text{if it splits},\qquad L_1+L_2=L .
 \end{array} \tag{1}
$$
The first line is used for $L>0$. One need **only** use that line to reduce loops. Given a complete pattern with tree pieces, leave a spanning tree of the pattern intact and first open its $L$ chords. This gives a single $(n+2L)$-leg tree. Open the remaining $|V|-1$ lines by the second line on trees. Both resulting trees at each split have fewer legs than the parent. This avoids any recursion into loop two-point functions with an external leg on shell. Disconnected vacuum factors are excluded throughout. For a partial cut one may run the same procedure on a completion and group all refinements, as proved below.

In this instruction opening a tree channel is ordinary factorization with the internal state sum left **uncontracted**. Return two independent tree functions, each conserving momentum on its own legs, and only subsequently pair the new states. This is also a way to implement it when simultaneous factorization limits of stripped functions would give $0/0$. Never divide by a helicity sum to try to separate its factors.

For the tree computation one can use the full trace expansion with cyclic orders modulo rotation, or a colour basis from the Jacobi identities. In each ordered tree shift adjacent legs $i,j$ by
$$
 \hat\lambda_i=\lambda_i+z\lambda_j,\quad
 \hat{\tilde\lambda}_j=\tilde\lambda_j-z\tilde\lambda_i,\quad
 \hat\eta_j=\eta_j-z\eta_i .
$$
Sum over separating planar channels of that order, at the zero of $\hat P^2$, with kernel $1/P^2$ and $\int d^4\eta_P$ on the two lower trees. This is the ordinary super-BCFW bridge. Its two three-point nodes insert the indicated null momentum transfer. Equivalently evaluate the bridge by its localized pole formula. The only seeds are
$$
 A_3^{\rm MHV}=\frac{\delta^8(\sum\lambda\eta)}{\langle12\rangle\langle23\rangle\langle31\rangle},
 \qquad A_3^{\overline{\rm MHV}}=
 \frac{\delta^4([12]\eta_3+[23]\eta_1+[31]\eta_2)}{[12][23][31]} .
$$
Tree correctness follows from the super-shift falloff and factorization, see [Arkani-Hamed, Cachazo and Kaplan](https://arxiv.org/abs/0808.1446). Use analytic continuation of the complete tree on special data. This is an on-shell diagram evaluation at every leaf of (1), with no off-shell current as an amplitude input.

## 2. The linear inverse in (1)

The following construction supplies an actual graph answer as opposed to instructions to test a proposed integrand. It also gives a proof that all the opening equations are compatible.

* Generate the connected graphs with labelled external legs and cubic and quartic interaction slots of the adjoint multiplet. Keep the slot for each half-edge. A slot carries a momentum, colour and field index. An internal edge identifies opposite momenta until opened. Keep the ordinary free propagators, using a generic null axial reference $r$ for the gluon. Its numerator up to conventions is
$$
 -g_{\mu\nu}+(q_\mu r_\nu+r_\mu q_\nu)/(q\cdot r).
$$
Keep the free fermion numerators and the scalar propagators as well. The axial gauge has a field-independent ghost determinant. Axial denominators are rational here, with no contour choice needed for cuts on the generic locus.
* At each slot vertex allow the finitely many component tensors of the appropriate valence times monomials of degree at most one in incident momenta at cubic vertices and degree zero at quartic ones. These degrees follow from the ordinary covariant kinetic, Yukawa and scalar potential terms. Take **independent coefficients on products**, one column for each decorated graph, so the inverse problem is linear. Include colour indices before trace reduction. One can use a fixed finite group and component indices or leave adjoint tensors in the usual structure-constant basis. The ordinary colour tensors $f$ and $ff$ suffice. Include the usual statistics signs, and symmetrize the columns over graph isomorphisms with the labelled external legs fixed. There are finitely many columns since $V_3+2V_4=n+2L-2$.
* To evaluate a column on a complete opening, sum over ways to mark edges yielding the specified pattern, delete their propagators, assign the independently supplied outgoing flag momenta, and attach the supplied physical wavefunctions. Compute every uncut momentum by conservation **in its own resulting tree**. Use the graded tensor convention when moving external fermions into the named flag order. The column thus gives a rational tensor in independent on-shell tree kinematics. No uncut denominator is identically singular on a generic tree chart. The two branches of every three-point piece are separate charts.
* More precisely, a graph weighted by $1/|\operatorname{Aut}G|$ is marked by **all** injections of the named oriented cut edges into distinct edges including the choices of ends. Use only markings with the specified allocation to labelled pieces. This gives weight $1/|\operatorname{Aut}(G,\mathrm{mark})|$ per orbit. If colours or field labels decorate the graph take automorphisms with those decorations, or sum over assignments inside the undecorated graph weight. The stabilizer is exactly the product of the automorphism groups of the open pieces fixing their flags. Regarded in reverse, any tuple of such pieces glues to exactly one marked graph. This proves the normalization, including for parallel lines, reversal of a self-edge and identical subgraphs. No division by a number of possible spanning trees occurs. The spanning tree in §1 selects an evaluation order, not a summand.
* Stack these column values into a matrix $B$ over constants by clearing denominators and equating polynomial coefficients on independent spinor charts, for all components. For instance, at valence at least four eliminate two dotted spinors using conservation on a nonzero angle-bracket patch. Use the elementary proportional-spinor charts at three points. The right hand side $b$ is (1) evaluated by the on-shell diagrams of §1, **before** state sums on the opened lines. Order columns by graph encodings and component and monomial indices. Keep the first independent columns and solve $B c=b$ there, setting all skipped coefficients to zero. Return the corresponding graphs with their slots sewn. This prescription is finite at every $L,n$.

For consistency, consider the ordinary local perturbative expansion only as an existence witness. Include formal self-contractions and external-leg insertions in the slot list until the external on-shell prescription is made. No value of a singular closed graph is required to generate a column. The actual local interaction tensors lie in the stated spans. Marking and opening them gives **all** tree diagrams at each piece with the correct weight by the gluing bijection. Their sum on independent on-shell legs equals precisely the physical tree from §1 by the tree Ward identities. This proves $b\in\operatorname{im} B$ without knowing any loop amplitude. It explains why imposing equality only after momentum identification would lose useful equations. The ordinary perturbative vertex coefficients are not used to compute $b$ or $c$.

For a partial opening $D$ with loops left, applying any complete opening of its pieces is just a larger marking. Marking in stages or at once has the same weight by the same stabilizer argument. Consequently
$$
 \partial_D(\ker B)\ \subseteq\
 \ker(\text{all complete openings of the remaining pieces}).
$$
On labelled disconnected pieces the latter quotient is the tensor product of the individual image spaces, by elementary linear algebra over the ground field on independent flag variables. Thus $\partial_D$ is well defined on the quotient and equals the tensor product of the lower answers there. This proves (1) for partial cuts, not merely for maximal cuts. To print a common representative of a partial cut, apply the specified independent-column choice on each remaining loop piece **before** identifying its flags. No assumption that two arbitrarily routed local formulae are pointwise equal is involved.

## 3. Sewing, routing and singularities

For a regular cut give a line colour contraction $\delta^{ab}$ in an orthonormal adjoint basis and state contraction
$$
 \int d^4\eta\,(\lambda,\tilde\lambda,\eta)\otimes(-\lambda,\tilde\lambda,\eta).
$$
The shorthand means evaluating the two flag slots with these arguments. It implements CPT pairing in chiral superspace. Keep all trace structures. On the null locus the axial numerator is the sum over the two physical gluon polarizations, and the free cut fermion numerator is its spin sum. Hence closing the flags is precisely the ordinary propagator cut. The unsewn equality implies equality after this contraction on **every** regular component. If computing residues of differential forms, use the same oriented Jacobian of the independent cut equations on both sides. Subsequent composite residues of equal meromorphic functions agree.

Fix orientations of the marked graph, choose a spanning tree and use each chord momentum as an independent four-vector. Conservation determines the other edges by the signed sum through the corresponding fundamental cut. Use the named line momenta, not faces of a drawing, to align different graphs on a cut. When a graph has uncut tree pieces, take their union and lift the chosen spanning tree of the pattern to get a spanning tree upstairs. For remaining loop pieces include their own chord bases. Changing the tree acts by an integral unimodular change of cycle basis and a translation by external momenta, since either fundamental cycle set is a basis of the integer cycle lattice. This also specifies how to substitute any repeated appearance of the same loop. It does not require a universal planar routing.

**Forward rule.** Perform all openings, tree summations and cancellations before imposing opposite momenta. A further cut is always taken before the specialization that would make it singular. A removable forward limit is then just the restriction of the resulting rational function, including after the state sum if necessary. For nontransverse or forced singular kinematics retain the following more informative regulated answer. Work on the product of independent massless momentum-conserving flag charts, keep the full meromorphic germ, then approach the desired point along a generic curve in those charts. One explicit choice at a smooth point is to add $t$ times independent symbolic directions to the free spinor coordinates before solving conservation. Use separate directions for different pieces. At a boundary use a chart on a branch approaching the point or first take the generic cut and then the indicated nested limits. Contract Grassmann variables in a fixed little-group frame continuing the paired frame. Retain Laurent coefficients, with the constant coefficient for a specified finite-part convention. If two orders of a singular limit differ, keep their prescriptions distinct. All these coefficients agree with the similarly regulated perturbative cut since the equality precedes the specialization. The construction never feeds a finite part back into (1). This avoids, for example, losing a pole of a further cut by first discarding a singular self-energy in a multiple forward limit.

As usual remove scaleless tadpoles and on-shell external self-energy graphs from the ordinary amputated massless output, after retaining the formal opening data. Such a graph cannot occur on a generic nonsingular tree cut unless opened through the offending part, in which case the remaining forced zero-momentum or on-shell external channel is singular. An external-leg convention for any such marked contributions can also be imposed directly before taking their regulated value. There is no claim that a nonremovable pole has a regulator-independent value. This convention separates regular unitarity from prescribing values on identically singular forward diagrams. See [global basis unitarity](https://arxiv.org/abs/2408.06686) and [loop-tree duality](https://arxiv.org/abs/1906.02218) for related treatments. Ordinary integrations and their infrared regulators are separate questions.

## 4. A subleading check with an actual colour sum

Cut three lines separating $(1^-,2^-)$ and $(3^+,4^+)$ at two loops. The pattern is two vertices with three parallel lines. Use $C=\{5,6,7\}$ on the left and $-C$ on the right. For a cyclic word $w$ let $A(w),S(w)$ be the cyclic products of angle and square brackets. Use angle-spinor sign reversal for negative flags. With a common phase stripped the state sum in orders $w,v$ is
$$
 \frac{\langle12\rangle^4[34]^4}{A(w)S(v)}
 +\frac{(\sum_{i<j\in C}\langle ij\rangle[ij])^4}{S(w)A(v)} .
$$
Indeed the first pair of MHV and anti-MHV trees has a single internal state assignment. In the opposite pair, for each supersymmetry index one sums over the pair of internal slots on the MHV side. Fourier duality on the anti-MHV side gives the complementary minor with the same permutation sign as Grassmann sewing. This gives the indicated sum to the fourth power. These are the only sectors by degree.

Use fundamental traces with unit completeness normalization for $U(N)$, whose central gluon decouples from the full tree. Sewing is a transposition of successors at each pair of flags. Empty boundary words give $N$. The script checks all $24^2$ pairs of cyclic words at exact momentum-conserving spinors, without a quotient by permutations of the labelled cut lines. There are 288 sewings with three boundaries and 288 with one. For two disks and three ribbons these have genus zero and one respectively. The coefficient of $\mathrm{tr}(1234)$ at $N^0$ in this test is
$$
 \frac{430983628675319}{2139683778719318081250}\ne0 .
$$
The leading $N^2$ single trace and a double trace are also nonzero. This checks the subleading signal **after** summation and tests all choices of the two free line momenta. The all-order proof is the opening and gluing argument, independent of these numbers.

The organization differs from matching an ordinary spanning set after the on-shell identifications. It inverts an edge-opening map on local slot tensors with independently variable physical flags. The construction trades compactness for a uniform recursion including nonplanar routings, without inferring the absence of poles at infinity for any shifted loop integrand.
