# PC-9572 · Joint projections with component-wide spin damping and a one-vertex existence test

**Partial result.** The regulator is nonlocal within each component. The local classical symbol is a fixed-graph statement. Existence of nonzero sectors on connected multivertex graphs remains open.

Gielen and Neves proposed the common label. I specify the regulated projection, isolate its spectator dependence and give a two-constraint control illustrating the unresolved joint condition.

I give **one** vacuum real-$SU(2)$ quantization. The physical answer is an orthogonal Hilbert sum of fixed-integration-constant sectors, with a spectral test for which vectors in an aggregate eigenspace actually solve every local equation. Both signs are exhibited only on the three-loop flower and disjoint copies. A soft spin and inverse-volume prescription in the ordering is important. A bare formal sum over all real values with a Lebesgue measure would in general miss these solutions.

The starting idea of imposing a cosmological-constant constraint at each vertex with a common additional label appears in [Gielen and Neves, Eqs. (18)–(21)](https://arxiv.org/pdf/2607.27344). The construction below specifies the operators, solves the common-kernel problem by compact spectral projections, and fixes a normalization of physical states. It works on all finite minimal embedded graphs on a compact oriented spatial manifold, with no symmetry reduction or upper spin cutoff. It is a master-constraint implementation. No off-shell representation of the full hypersurface-deformation algebra or uniqueness of the regularization is claimed.

## 1. Conventions and graph space

Let $C$ include the factor $1/(2\kappa)$ of the question and write the density equation $C=\lambda\sqrt q$. Thus $\lambda=\Lambda/(2\kappa)$ if $\Lambda$ multiplies volume in the unnormalized equation (21) there. The global Hamiltonian on the constraint surface is $\lambda\int\tilde N_0$ in this convention. Use the corresponding prescribed four-volume time $dT=dt\int\tilde N_0$. An opposite sign convention for the constant reverses the sign of the time phase.

Use the usual holonomy-flux Hilbert space and impose Gauss by invariant intertwiners. Decompose by minimal graphs, removing spin-zero edges and artificial subdivision points. In a graph block the space is the gauge-invariant subspace of $L^2(SU(2)^{E(\Gamma)})$ with each essential edge in nonzero spin. Retain arbitrary valences, cycles, disconnected graphs and embeddings. Use orientation-preserving diffeomorphism averaging with graph symmetry projection and unit norm per normalized orbit representative as in [connection quantization by group averaging](https://arxiv.org/abs/gr-qc/9504018). Equivalently choose one embedded representative per orbit and impose invariance under its finite induced permutation and edge-reversal symmetries. Possible moduli may remain. Individual numbered vertex equations will be imposed on a representative **before** projecting their joint kernel to graph symmetry invariants. Averaging each equation separately could lose local information.

The construction first operates within each connected graph component $c$. Exclude an identically zero *component volume* from the physical norm as described in §3. In particular it does not assign the empty graph at arbitrary $\lambda$ as evidence for a spectrum. Vertices of zero volume inside nonzero-volume components are allowed, and their local equations must still hold.

## 2. Vertex stencil before spectral damping

Here are details to fix the quantization beyond abstract spectral assumptions. We use the [volume construction](https://arxiv.org/abs/gr-qc/9711031), [extrinsic-curvature bracket trick](https://arxiv.org/abs/gr-qc/9606089) and the graph-preserving approach of [Giesel and Thiemann](https://arxiv.org/abs/0711.0119), with the following choices.

Let $I,J,K$ be outgoing germs at $v$, counting both ends of a loop. Write $\sigma_{IJK}$ for the oriented tangent determinant sign, zero for dependence. Let $E_I$ be the outgoing flux angular momentum in units $\kappa\gamma\hbar$, with the usual opposite right action at the target. Take
$$
 q_v=\frac1{48}\sum_{IJK}\sigma_{IJK} E_I\cdot(E_J\times E_K),
       \qquad V_v=\sqrt{|q_v|},\qquad V=\sum_{v\in c} V_v .           \tag{1}
$$
Signs of fluxes use $\{h_I,E_I^i\}=\kappa\gamma\,\tau_i h_I$ at the source, $\tau_i=-i\sigma_i^{\rm Pauli}/2$. The vertex volume operators commute strongly since at opposite ends of an edge the two actions commute, and are given by finite spin-block spectral calculus. We use $E_I$ including the displayed units.

Use the fundamental holonomy $h_I$ of the entire oriented edge starting in $I$. For two germs choose the average over shortest simple polygonal circuits in the graph leaving along $I$ and returning backwards along $J$. Here shortest counts edges. For a pair of distinct self-loops use instead their group commutator in those orientations. If there is no prescription for a pair use zero. Set
$$
 F_{IJ}^i=-\operatorname{tr}\tau_i(h_{\rm circuit}-h_{\rm circuit}^{-1}),
$$
averaging the displayed expression over the choices. On cubic meshes this is the elementary plaquette away from small periodic identifications. A loop is treated by its two germs in (1), without adding an artificial subdivision.

For a scalar $B$ use the three components of the edge bracket
$$
  d_I^i(B)=-2\operatorname{tr}\left[
                 \tau_i\frac{[h_I,B]}{i\hbar}h_I^{-1}\right].
$$
Write $\operatorname{Sym}$ for half the sum with the formal adjoint on the polynomial spin domain, componentwise for vectors. Form on the full component graph space, allowing temporary representation changes,
$$
 \begin{aligned}
 e_I&=\frac2{\kappa\gamma}\operatorname{Sym} d_I(V),\\
 R_v^E&=\frac1{16\kappa}\sum_{IJK}\sigma_{IJK}
                       \operatorname{Sym}( e_K\cdot F_{IJ}),\\
 B_K&=\frac{[\sum_v R_v^E,V]}{i\hbar\gamma^2},\qquad
 K_I=\frac1{\kappa\gamma}\operatorname{Sym} d_I(B_K),\\
 R_v&=R_v^E-\frac{1+\gamma^2}{16\kappa}
            \sum_{IJK}\sigma_{IJK}
                        \operatorname{Sym}(e_K\cdot(K_I\times K_J)).
 \end{aligned}                                                     \tag{2}
$$
$B_K$ denotes one integrated scalar independent of the germ index. Finally compress $R_v$ to the minimal graph block. This last projection prevents ambiguity from a change of supporting graph. Scalar vertex operators are gauge invariant, since all open adjoint indices are contracted at the base and the endpoint transformations cancel in the bracket. The prescriptions are equivariant, including the averages over circuits. Formula (2) is a finite matrix on input spin labels in the sense of finitely many output labels per basis vector. It is symmetric on the finite span there.

**Classical normalization.** In a positive triad chart $e_a=2\{A_a,V\}/(\kappa\gamma)$ and $\{C_E[1],V\}/\gamma^2=\int K_a^i E^a_i$. The latter follows by varying $C_E=(2\kappa)^{-1}\int\epsilon^{abc} e_c\cdot F_{ab}$ in the connection and using $D_A e=D_\Gamma e+\gamma[K,e]$. The compatible term drops under antisymmetrization. Varying the integral of $K E$ in the triad then gives $K_a=\{A_a,\int K E\}/(\kappa\gamma)$, using that the integrated variation of the spin connection contracted with the triad is a boundary term. Thus $e_K\cdot(K_I\times K_J)$ supplies the required Lorentzian term. These formulas specify the convention on an oriented classical sheet.

On a regular cubic refinement with smooth nondegenerate data, fluxes are face areas times the triad density components in their respective frames. At a cubic vertex (1) gives the square root of the absolute determinant of the three half-differences of opposite fluxes. Each end contributes half of the edge coframe in the volume bracket. The plaquette gives the curvature times its area. The eight sign choices for each ordered triple give the factor $1/8$ in (2) relative to $1/(2\kappa)$. These are Riemann approximations to the density. The nested classical brackets have the same smooth-stencil limit. To see the variation rule, use the scaled edge logarithm divided by mesh size $h$ and the flux divided by $h^2$. Their mixed bracket has leading factor $\kappa\gamma/h^3$ with a smooth $I+O(h)$ frame matrix. The rescaled flux-flux bracket contributes $O(h^{-2})$. Total sums have cell factor $h^3$ and their variational derivatives are obtained by transferring each finite difference to the coefficient with the opposite difference. On smooth sampled fields the coefficients and their fixed finite differences converge by Taylor expansion. In particular the plaquette divided by $h^2$ is the antisymmetric first difference of the connection plus its commutator and a smooth $O(h)$ stencil remainder, and opposite flux transports are smooth frame factors. Summation by parts cancels the inverse mesh factors in first variations and also in subsequent variations of the resulting local sums. Hence the integrated Poisson bracket and its edge derivative have the stated continuum leading terms. This is a classical consistency check on regular refinements. Irregular and sparse graphs prescribe a continuation of the regulator, without an assertion of convergence for arbitrary graph sequences.

## 3. Ordering and local equations on a Hilbert space

Fix an area $A_0>0$, write $a_P=\hbar\kappa|\gamma|$, $\delta=a_P^{3/2}$, and use the positive spin factor
$$
 D=\exp\!\left[-(a_P/A_0)^4\sum_{e\in c} j_e(j_e+1)\right].
$$
This regulator is **component-wide**. In a spin basis a matrix element of the raw vertex operator between labels $j,j'$ is multiplied by $D(j)D(j')$ before volume dressing. A remote unchanged edge of spin $k$ therefore contributes $\exp[-2(a_P/A_0)^4 k(k+1)]$ even if the stencil never touches it. This effect has no distance cutoff. Both $D$ and the component volume dressing preclude strict vertex locality at finite regulator.

The rationale is a regulated approximation to the classical vertex constraint on a fixed finite graph. Symmetric insertion preserves the adjoint pairing of matrix elements, and the volume factors in $C_v$ cancel in the nondegenerate principal symbol. More precisely on regular fixed-flux packets $V^{1/2}W$ has leading scalar one, with correction of order $\delta/V$ away from zero volume. The two spin factors also tend to one on this scaling. This only recovers the intended local classical symbol to leading order. Neither that argument nor the compact spectral construction is uniform as the number of spectator edges grows. Replacing the regulator by a purely vertex-local one can leave infinitely many spectator blocks unsuppressed, so no such replacement is made here.

All spins are retained. This is a choice of soft regularization **kept in the theory**. For fixed classical edge fluxes on a fixed graph $j=O(\hbar^{-1})$, hence $D=1+O(\hbar^2)$. Together with the volume factor below it leaves the classical principal symbol unchanged on nondegenerate data. The spectral conclusions need not hold if one discards it at fixed $\hbar$.

Let $P_+$ project off $\ker V$ and use the positive support $\mathcal H_+$. Set
$$
 W=P_+(V+\delta)^{-1/2},\qquad
 A_v=W D R_v D W,\qquad
 B_v=V_v/V\ \text{on }\mathcal H_+,\qquad A=\sum_v A_v .           \tag{3}
$$
The ratio $B_v$ uses joint spectral calculus. $0\le B_v\le I$ and $\sum_v B_v=I$. Our ordered weight-one constraint operator is
$$
            C_v=V^{1/2} A_v V^{1/2}.
$$
In other words the raw (2) is symmetrically dressed by $D\sqrt{V/(V+\delta)}$. The component total volume is used in this regularization, which is graph dependent and not strictly vertex local in its ordering factors. Its purpose is to control arbitrarily small positive component volumes without altering the volume on the right side.

All $A_v$ and $C_v$ so defined extend to bounded compact self-adjoint operators on the component graph block. Indeed the edge spin labels change by at most a fixed amount per factor in (2). Holonomy multiplication has bounded norm, volumes have block norms bounded by a fixed polynomial in the largest spin, and the finite products and commutators have the same type of bound at fixed graph and $\hbar$. The number of magnetic and intertwiner labels also grows at most polynomially on each fixed finite graph. The positive spin damping on both sides therefore gives even Hilbert–Schmidt bounds. The factors $W$ are bounded, commute with $D$ and are block diagonal. This proves the assertion by finite-spin approximation. $V_v$ itself is the ordinary unbounded positive volume on its spectral domain.

Use the volume norm $\|V^{1/2}\psi\|$ on finite vectors modulo the null component and complete. The map $\psi\mapsto f=V^{1/2}\psi$ identifies the completion with $\mathcal H_+$ because each finite positive-eigenvalue vector has a preimage. Thus the weight-one weak equations against finite test vectors become the **bounded** equations
$$
                          A_v f=\lambda B_v f\qquad(v\in c).        \tag{4}
$$
There is no unbounded inverse applied to an arbitrary completed vector. Equivalently $V^{-1/2} f$ is a well-defined distribution on the finite volume-eigenbasis span. The equivalence follows by inserting $C_v=V^{1/2} A_v V^{1/2}$ and $V_v=V^{1/2}B_v V^{1/2}$ in each pairing. Distinct connected components use the tensor product of the volume norms. Testing a component equation leaves the other factors unchanged. Zero-volume vertices in a retained component enforce $A_v f=0$ on a vector annihilated by $B_v$. One cannot simply divide by each vertex volume.

## 4. Physical projection, inner product and dynamics

For a single component, compactness of $A$ gives orthogonal eigenprojections $E_\lambda$, including its kernel at zero. A limit point at zero without an eigenvector contributes no zero eigenspace. Summing (4) proves that any physical $f$ must lie in $E_\lambda\mathcal H_+$. Conversely impose the residual equations in that subspace. The full answer for the component is
$$
 \begin{aligned}
 M_\lambda &= E_\lambda\sum_v(A_v-\lambda B_v)^*(A_v-\lambda B_v)E_\lambda,\\
 \mathcal S_{c,\lambda}&=
             \operatorname{ran}\!\left(\lim_{t\to\infty}
                         e^{-t M_\lambda} E_\lambda\right).
 \end{aligned}                                                     \tag{5}
$$
The limit is strong by spectral calculus. Zero expectation of the sum of squares is equivalent to vanishing of every row. Thus (5) gives exactly the joint kernel, even for noncommuting rows. At nonzero eigenvalue the residual test is finite-dimensional. The calculation does not replace the local constraints by their sum.

For each graph take the tensor product over its components **at the same $\lambda$**, and project to the finite graph symmetry invariants. Call this projection $P_{\rm sym}$. It preserves that product by equivariance. Define
$$
 \mathcal H_\lambda^{\rm LQG}
   =\bigoplus_{[\Gamma]} P_{\rm sym}
              \bigotimes_{c\subset\Gamma}\mathcal S_{c,\lambda},
 \qquad
 \mathcal H_{\rm phys}=\bigoplus_\lambda\mathcal H_\lambda^{\rm LQG}. \tag{6}
$$
Use the ordinary sum of inner products of the $f$ vectors. This is a specific positive physical inner product. Only the graph combinatorics and tangent sign data, from a countable list, enter the component operator matrices, even if the embedding orbits are not countable. Thus the possible eigenvalues form a countable union of countable sets. Each vector anyway has countable support in the Hilbert sum. One can equivalently obtain (6) inside the graph-reference initial-data spaces: take the orthogonal sum of (5), retaining just equal eigenvalues across components. Distinct sectors are already orthogonal there by self-adjointness of $A$.

There is also a label-free constraint description on each connected component. Impose $A_v-B_v A$ on the largest subspace invariant under $\exp(-iTA)$ on which all these rows vanish. Equality across components requires their $A$'s to agree. Taking strong time means of $e^{i\lambda T}e^{-iTA}$ projects onto $E_\lambda$, so invariance forces precisely (5) on each spectral part. This shows why testing the difference equations at a single instant without checking preservation might be insufficient.

Time translation on (6) is multiplication by $\exp[-i\lambda(T-T_0)/\hbar]$. It is unitary and strongly continuous, with self-adjoint generator given by $\lambda$ on the square-summable weighted domain $\sum_\lambda \lambda^2\|f_\lambda\|^2<\infty$. Equivalently the fixed-label equations use $C_v-i\hbar V_v\partial_T$. The local residuals, Gauss invariance and graph symmetry invariance are all preserved. Relative phases of different constants are allowed. A direct sum of eigenspaces does not by itself imply a superselection rule for every observable.

## 5. Existence on a single vertex and disjoint copies

It is necessary to check that the common-kernel prescription is not empty or confined to zero-volume solutions. Take a vertex with three self-loops, with paired opposite tangents along three independent axes. These can be embedded without additional intersections. There is only one local equation and $B_v=I$. We prove that the raw symmetric operator $R_v$ has both positive and negative expectation values on finite gauge- and symmetry-invariant vectors of positive volume support. This suffices because $DW$ is invertible on each finite positive volume block; replacing such a trial vector $u$ by $(DW)^{-1}u$ gives the same sign for $A_v$. Compact self-adjointness then supplies actual eigenvectors with both signs.

First compute the classical symbol. At $h_i=\exp(c\tau_i)$ and outgoing positive-axis fluxes $p\,\mathbf e_i$, $p>0$, the opposite fluxes are their negatives and closure holds. The volume is $p^{3/2}$, the integrated Euclidean term is $3\sqrt p\sin^2 c/\kappa$. In fact the component along the third axis of the oriented group commutator curvature of the first two axes is $\sin^2 c$, with the corresponding signed permutations. The Poisson bracket on the isotropic locus is $\{c,p\}=\kappa\gamma/3$. This restriction computes the needed brackets there: the simultaneous proper signed permutations of the axes and internal frame fix this locus, their fixed tangent space consists of the two common axial variations, and the Hamiltonian vector fields of the invariant scalars preserve it. Equivalently the individual first derivatives are equal along the three axes with no transverse vector part by the stabilizer of each axis. Hence $B_K=3p\sin(2c)/(2\gamma)$ and $K_i=\mathbf e_i\sin(2c)/(2\gamma)$. The resulting symbol is
$$
   \frac{3\sqrt p}{\kappa}
          \left[\sin^2 c-\frac{1+\gamma^2}{4\gamma^2}\sin^2(2c)\right].
                                                                    \tag{7}
$$
It is negative for sufficiently small nonzero $c$ and positive at $\pi/2$. The one-vertex graph still has three independent $SU(2)$ variables. Using two classical points to test signs does not restrict its quantum states to an isotropic system.

Here are details justifying promotion of this symbol test to actual signs in the spin space. Temporarily replace $\hbar$ by a small parameter $h$ in the **raw** operators. Near either point the conjugation action on $SU(2)^3$ is free modulo its center. The three holonomies have distinct rotation axes with common centralizer the center. The zero-Gauss covector descends to the cotangent space of the smooth local quotient because it annihilates orbit directions. In a quotient chart take a smooth compact packet of coordinate width $\sqrt h$ with phase the corresponding linear momentum phase divided by $h$, normalize and lift invariantly. If necessary perturb the point slightly within the reduced open sign region so different effective finite graph-symmetry images of its base point have disjoint neighborhoods. This is possible by avoiding the fixed loci of the finitely many nontrivial analytic actions. Average the packets over that finite group and normalize. The effective action here is by signed permutations preserving orientation; they preserve the symbol. A symmetry trivial on the quotient makes no change to the lift.

For clarity one can verify the leading symbol rule for (2) directly on these packets.

* For polynomial differential operators in $h$ times invariant derivatives and smooth multiplication, the product rule gives multiplication of leading symbols and the canonical Poisson bracket for the commutator divided by $ih$. The statement applies componentwise to matrix multiplication with a scalar operator. The packet expectation converges to the symbol at its center, uniformly on the gauge orbit for an invariant expression.
* To handle $V_v=\sqrt{|q_v|}$ expand the square-root function to any fixed high Taylor order about its nonzero classical argument $q_0$. For the self-adjoint polynomial $q_v$ at parameter $h$, the spectral remainder is bounded in norm on a vector by $C_n\|(q_v-q_0)^{n+1}u\|$. Indeed the scalar Taylor error has this global bound by continuity away from $q_0$ and polynomial growth. On the lifted packet, also after applying fixed products of scaled polynomial operators, this last norm is $O(h^{(n+1)/2})$. In local orbit and quotient coordinates conjugate the phase away and rescale the transverse packet coordinates by $\sqrt h$. The constant coefficient of $q_v-q_0$ vanishes all along the orbit, leaving at least one factor of $\sqrt h$ for each application. Derivatives in the orbit directions are scaled by $h$. The same estimates hold with any fixed additional scaled Sobolev norm, by using powers of one plus the scaled sum of edge Casimirs, which commutes with $q_v$.
* Replace the volume factors from right to left, choosing Taylor order larger than twice the total number of inverse $h$ factors in the nested commutators plus a margin. Remaining left factors have at most fixed scaled Sobolev growth by the polynomial spin-block bounds. The errors vanish. For the Taylor polynomials the ordinary product rule above gives (7), since only finitely many derivatives of the volume symbol enter and they agree at the point. Off-diagonal expectations between packets with disjoint configuration support vanish to this accuracy by the same polynomial replacement.
* Projection to nonzero edge spins and positive volume support costs a vanishing error to arbitrarily high order. Apply the same centered-power estimate to each scaled Casimir and to $q_v$; their classical values are separated from zero. On the discarded spectral subspace the corresponding centered power is bounded below by a fixed positive number. This bound also holds for the packet tails in the scaled Sobolev norms just used. At any fixed small $h$ the resulting smooth vectors can be approximated by finite spin sums preserving both symmetries and the volume projection, with convergence of the expectation by polynomial block growth.

Finally the raw operator (2) is homogeneous in $\hbar$ with overall factor $\hbar^{1/2}$. Volume contributes power $3/2$, the coframe $1/2$, the integrated curvature bracket $1$, and the edge extrinsic curvature $0$. The projections used above are independent of this scale. Consequently the finite-vector sign tests at small $h$ hold for **any** fixed positive $\hbar$. This proves the assertion without assuming a semiclassical convergence theorem for the physical space.

Take several disjoint copies of such a graph and identical nonzero eigenvectors with a common eigenvalue. Their tensor product satisfies every local equation and survives component permutations. The loops may be placed in distinct knotting classes with the same local data. The prescription also acts on connected many-vertex graphs without restricting spins or intertwiners to agree at different sites. On those graphs one must apply (5), and some joint kernels may be empty. The construction proves existence of nondegenerate component solutions and nontrivial time phases, not semiclassical richness on every graph.

The choice of a compact regularized component operator and a volume completion is substantive. The result is the physical Hilbert space for this quantization. It does not identify the spaces for other orderings, imply a continuous Lebesgue spectrum, or establish a continuum gravitational limit of the physical inner product. For comparison the homogeneous unimodular construction is discussed by [Chiou and Geiller](https://arxiv.org/abs/1007.0735).

## Joint solvability remains a separate test

Already in a two-constraint pencil take $B_1=B_2=I/2$, $A_1=\operatorname{diag}(1,2)$ and $A_2=\operatorname{diag}(2,1)$. Their sum has eigenvalue 3 everywhere but the first residual has no kernel at 3. This elementary control illustrates the missing step. It is not a gravitational counterexample. A connected graph with two or more interacting vertices and a nonzero common eigenvalue has not been constructed here.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009572/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13520#issuecomment-8204475724) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/cfc981c27d52684711a20622d53a421701818135/problems/gravitation/PC-009572-unimodular-sectors) · [Sources and checks](README.md)
