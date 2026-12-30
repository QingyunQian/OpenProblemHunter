# First and second moments of a graph-changing Master Constraint

**Partial result.** The optional-loop construction gives moment concentration on the chosen graph sectors. It uses N = n⁸ from the global mesh and a graph-preserving operator on the orthogonal remainder. It does not supply a uniform graph-changing prescription. The fixed-operator product matches two moments of the Master Constraint while its total volume grows as mₙ⁴ times the classical scale. This does not solve fixed-operator semiclassical approximation of the labelled geometry.

**Moment calculation for the following regularization.** I use the vacuum theory on an oriented three-torus, with arbitrary smooth nondegenerate $SU(2)$ gravitational data satisfying Gauss, modulo gauge and spatial diffeomorphisms. No homogeneity, graph symmetry of the data or vanishing of the Hamiltonian constraint is required. The Master Constraint tested is
$$
     \mathcal M[A,E]=\int_{T^3}\frac{C(x)^2}{\sqrt{q(x)}}\,d^3x ,
$$
where $C$ includes $1/(2\kappa)$, $\kappa=8\pi G$, and $\gamma>0$. A conventional extra factor $1/2$ can be applied throughout.

There are two results below. First, a refining family with the usual small-Planck-area correspondence limit has both requested moments, with the classical flux and curvature labels sampled from the given fields. Second, the same construction gives normalized states for **one fixed operator**, with no parameter varied in that operator. The fixed-operator argument uses many graph components and asserts the two moments asked for, without claiming concentration of every geometric observable in the original units.

The freedom to fix the quantization is material. The curvature operator will actually create and remove edges and a four-valent vertex. Its classical signal in the states comes from interference between empty and occupied loops. There are a growing finite number of possible loops on each refining skeleton. This is not the assertion that a previously specified graph-changing prescription, for instance a single unaveraged new loop per wedge, has the same limit.

## 1. Graph blocks on the diffeomorphism quotient

Use finite piecewise smooth graphs, with smooth germs in the construction, orientation-preserving smooth diffeomorphism equivalence and gauge-invariant spin networks. Equivalently use piecewise analytic graphs and orbit equivalence by smooth diffeomorphisms taking one such finite graph to the other. Use the usual orbit Hilbert norm, with the finite graph-symmetry projection, as in [group averaging](https://arxiv.org/abs/gr-qc/9504018). Remove spin-zero edges and artificial subdivisions before testing graph class. We specify the operator directly on orthogonal graph-class blocks. This avoids any requirement of a diffeomorphism-invariant measure on locations of newly created arcs.

Here are explicit bookkeeping details. They allow the finite-loop tensor calculations to take place **isometrically** in $\mathcal H_{\rm diff}$.

* For $n\ge5$ take the periodic cubic mesh of spacing $h=1/n$. Call its six-valent part the skeleton. Give it a root and an ordered frame by attaching two compulsory one-edge self-loops at one vertex. Their outgoing ends are tangent to the first and second positive axes and to the first and third positive axes, respectively. Give the four contacts distinct finite orders, for instance $10d+2,\ldots,10d+5$, with a positive integer $d$ marking the component. Here order is the order of first transverse departure from the smooth skeleton edge in a regular local parameter. It is invariant under smooth ambient diffeomorphisms. The markers carry nonzero spin. They will also fix a gauge frame.
* Allow $m\ge1$ disjoint translated copies of this periodic skeleton, marked $d=1,\ldots,m$. Generic translations separate their edges. Choose one such template for each $n,m$. At each vertex and each ordered pair $(I,J)$ of perpendicular outgoing skeleton edges put $N=n^8$ optional circuits. Their basepoint contacts with $I,J$ have orders $2s+2,2s+3$ for circuit $s=1,\ldots,N$. A circuit runs from $v$ to a new vertex $w$, once around a loop at $w$, and back along a different edge to $v$. At $w$ take the two passages smoothly paired with independent tangent lines, so the pairings distinguish the continued path. All non-base vertices are distinct. The circuits can be drawn with disjoint interiors except for the indicated self-crossing: finitely many arcs with prescribed germs can be joined in three dimensions in general position. One may use arbitrarily close copies of a plaquette with tiny modifications at the ends and for the crossing. The construction only requires its leading oriented area $h^2$, with $O(h^3)$ error. For many copies, the small separations of all strands can be chosen as small as necessary.
* The underlying skeleton is recovered by the vertices of valence at least six and edges between different such vertices. The four-valent vertices are recognizable, as are the root loops. The rooted ordered cubic graph has no vertex or edge permutation left. For example, opposite directions are identified by tangencies, and elementary four-cycles propagate the three directions at a vertex to all its neighbors. The component numbers prevent exchanges. The ordered contact orders distinguish all optional circuits. Orientation of their internal loop is fixed by the paired passages. Hence no distinct subsets of the indicated circuits or different labelled positions in a template are identified in the quotient. Variations of a diffeomorphism fixing every oriented edge act trivially on its holonomies. This explains the otherwise inessential markings.

For an optional circuit take the subspace of functions depending on its three holonomies through their ordered product $U\in SU(2)$. It is isometric to a single Haar factor by Haar invariance and satisfies Gauss at the new vertex. The constant vector means the circuit is absent. Every nonzero Peter–Weyl spin in that factor involves all three edges and a genuine four-valent vertex. Subdivision or a bivalent rerouting cannot remove this vertex. Orthogonality of the orbit sectors and the absence of graph symmetry factors just proved identify the tensor description including the constant vector with the corresponding direct sum of minimal orbit sectors. Keep all skeleton and marker edges in nonzero spin, and impose vertex Gauss on the product, with $U$ transformed by conjugation at its base. Denote these closed blocks by $\mathcal B_{n,m}$. A single lifted component has the same representation regardless of the integer used to distinguish it. No Hilbert-space factor in this construction is an external matter label.

## 2. Operator

The construction uses a global block label to decide how many optional loops to introduce. The other blocks carry a graph-preserving action. Descent on these marked blocks is weaker than a single local diffeomorphism-covariant graph-changing prescription on all graphs.

I give the ordering, including an extension outside these blocks. Write $b>0$ for the parameter in the commutator in units with physical $\hbar=1$; **the fixed operator below uses $b=1$**. Auxiliary $b$ is convenient for proving a scaling identity. On a skeleton take fundamental holonomies $H_I$, outgoing flux angular momenta $E_I$ including $\kappa\gamma b$ with the opposite right action at the target, and
$$
 V_v=\sqrt{\left|\frac1{48}\sum_{IJK}\sigma_{IJK}
                         E_I\cdot(E_J\times E_K)\right|},
        \qquad V=\sum V_v.
$$
Indices run over ordered outgoing skeleton germs, $\sigma$ is the oriented tangent sign. Volumes use skeleton fluxes only. The markers specify the graph and a gauge frame, the optional circuits sample curvature. See [the volume operator](https://arxiv.org/abs/gr-qc/9711031). Put $\tau_i=-i\sigma_i^{\rm Pauli}/2$, $f_i(U)=-\operatorname{tr}\tau_i(U-U^{-1})$ and
$$
 d_I^i(B)=-2\operatorname{tr}\left(\tau_i
                \frac{[H_I,B]}{ib}H_I^{-1}\right),\qquad
 e_I=\frac{2}{\kappa\gamma}\operatorname{Sym} d_I(V).
$$
$\operatorname{Sym}$ takes half the sum with the formal adjoint on finite spin vectors. For a wedge field $F$ define
$$
       E_v^{\rm curv}(F)=\frac1{16\kappa}\sum_{IJK}
                     \sigma_{IJK}\operatorname{Sym}(e_K\cdot F_{IJ}).
$$
Take $F^0_{IJ}=f(H_{\square IJ})$ on the skeleton elementary plaquette. As a separate regularization of the extrinsic-curvature operator use the [connection-volume bracket identities](https://arxiv.org/abs/gr-qc/9606089):
$$
 B=\frac{[\sum_v E_v^{\rm curv}(F^0),V]}{ib\gamma^2},\qquad
 K_I=\frac1{\kappa\gamma}\operatorname{Sym} d_I(B).
$$
In the actual Hamiltonian density use the independent **graph-changing** curvature
$$
 F^+_{v,IJ}=\frac1N\sum_{s=1}^N f(U_{v,IJ,s}),\qquad
 R_v=E_v^{\rm curv}(F^+)-\frac{1+\gamma^2}{16\kappa}
            \sum_{IJK}\sigma_{IJK}
                        \operatorname{Sym}(e_K\cdot(K_I\times K_J)).
$$
The separate curvature in the bracket defining $K$ matters: a fresh loop independent of the skeleton flux would not differentiate like a plaquette. Compress each completed $R_v$ to nonzero skeleton spins. Use
$$
        \widehat{\mathcal M}_b
           =\sum_v R_v^*\big[V_v+(\kappa\gamma b)^{3/2}\big]^{-1}R_v .
                                                                    \tag{1}
$$
The regulator of the inverse has the units of a Planck volume. All expressions are gauge invariant after contractions. Use the positive Friedrichs realization from finite spin vectors. The matrix is symmetric nonnegative there, with finitely many outputs per input. Finite vectors belong to the domain of every power of the extension since the core action preserves this span. For $m$ components (1) acts additively.

For definiteness on the orthogonal remainder of the orbit Hilbert space take the graph-preserving version: use all germs, replace both curvatures by $f$ averaged over shortest elementary graph circuits through the wedge, and use zero when none exist. For two distinct self-loops use their oriented group commutator. Compress to nonzero essential edge spins, average over graph symmetries and compress the positive quadratic expression to the remainder. Take the Friedrichs extension there too. All the projections preserve the finite span, since for given spins the invariant tensor spaces and the routings through an added vertex are finite dimensional. This specifies one positive operator on the whole space, with the stated blocks reducing it. Its graph dependence and the large loop multiplicity are regularization choices.

Multiplication by $f_i$ sends the constant slot to spin $1/2$ and has a nonzero reverse matrix element. Even after squaring in (1), terms using two different empty slots of one wedge create **two** four-valent vertices. For example the term bilinear in those two slots has coefficient the symmetrized product of the same contracted coframe with the positive inverse between its factors. It is nonzero on nondegenerate skeleton packets, as is also seen from the nonzero principal symbol for that product in §4. No Lorentzian or single-slot term produces this pair of new vertices.

## 3. Classical skeleton labels and exact Gauss closure

Fix one representative of the classical spatial orbit, or transport the auxiliary coordinate mesh along a change of representative. A set-theoretic choice of representative is enough for a family labelled by orbits. No preferred metric on physical space enters (1). Different auxiliary prescriptions need not give the same finite-resolution state.

First take one component. Label links with the actual connection holonomies along the periodic mesh and approximate fluxes by $h^2$ times the corresponding $E^i$ at each link midpoint parallel transported to the source. Use the opposite transported negative at the target. With holonomies oriented from target frame to source frame this uses the covariant derivative $D_A=\partial+[A,\cdot]$. Correct the flux labels to satisfy the discrete Gauss law **exactly**. I include the estimate since averaging a packet with a fixed Gauss mismatch as $b\to0$ need not preserve the packet.

Let $D_h$ be the forward covariant difference from vertex to link values divided by $h$, and take adjoints with mesh weight $h^3$. On the rescaled midpoint fluxes $X=E_{\rm edge}/h^2$ the defect $r=D_h^* X$ is $O(h^2)$ in every fixed discrete Sobolev norm. This is the centered difference of opposite half-link transports and uses $D_{A,i}E^i=0$. Set
$$
         X_{\rm corr}=X-D_h(D_h^*D_h)^\dagger r .                   \tag{2}
$$
The dagger denotes the pseudoinverse and $r$ is orthogonal to the kernel. In particular no harmonic compatibility condition has been assumed silently.

The correction is $O(h^2)$ including every fixed order of finite differences. Here is a proof on the torus. Use the standard discrete Fourier Sobolev norms with centered representatives of frequencies. The ordinary forward symbol has magnitude $2|\sin(\pi j/n)|/h$ in direction $j$, uniformly comparable to $|j|$ on the frequency box. $D_h$ differs from the ordinary gradient by a shifted multiplication bounded in every fixed nonnegative integer Sobolev norm since holonomy minus identity divided by $h$ has bounded differences of every fixed order. The same holds for the adjoints of the zero-order differences. Hence $D_h^*D_h$ is the ordinary positive lattice Laplacian plus an operator bounded from $H^{s+1}$ to $H^s$ uniformly. Fourier estimation and interpolation give
$$
          \|u\|_{s+2}\le C_s(\|D_h^*D_h u\|_s+\|u\|_0).
$$
On the orthogonal complement of the kernel the Poincaré constant is uniform. Otherwise normalized vectors with $\|D_hu\|_0\to0$ have bounded ordinary discrete $H^1$ norm. Their trigonometric interpolants have a strongly convergent $L^2$ subsequence by the Fourier tail bound. Testing the covariant difference against smooth samples shows the limit is parallel. Every smooth parallel section samples to an exact lattice kernel vector by the choice of transport. Orthogonality therefore forces the limit to vanish, a contradiction. These estimates and discrete Sobolev embedding (by the same Fourier sums) prove the asserted correction bound.

We record the classical limit of the skeleton symbols in (1). Write $Y_{v,IJ}=f(H_{\square IJ})$. In classical formulas let $R_v(Y)$ use this mean value for each $F^+$. On the oriented nondegenerate sheet,
$$
              V_v=h^3(\sqrt q(v)+O(h)),\qquad
              R_v(Y)=h^3(C(v)+O(h)).                               \tag{3}
$$
In particular $V_v\ge c h^3$. For detail, the determinant in the volume equals the determinant of the half-differences of the opposite fluxes. Each endpoint contributes half of the edge coframe to the volume bracket. The wedge holonomy gives $h^2 F_{IJ}^{\rm continuum}+O(h^3)$ in the signed axial directions. The eight sign choices cancel the divisor eight in the sums. The integrated curvature bracket gives $\{C_E[1],V\}/\gamma^2=\int K_a^i E^a_i$. This follows by varying the curvature in $\int\epsilon^{abc}e_c\cdot F_{ab}/(2\kappa)$ and using the compatibility of the spin connection. Varying the integrated trace in the flux then gives $K_a=\{A_a,\int K E\}/(\kappa\gamma)$ since the integrated contracted spin-connection variation is a boundary term. Thus the last term of $R_v$ has the ordinary real-connection Lorentzian coefficient.

For the discretized brackets one needs consistency of first variations too. In variables $\log H_I/h,X_{\rm corr}$ the mixed bracket has the continuum matrix times $h^{-3}$ with $O(h)$ relative frame error; the rescaled flux self-bracket is $O(h^{-2})$. The holonomy plaquette divided by $h^2$ has a first-difference term, the connection commutator and $O(h)$ times a smooth local stencil. This follows by expanding the four exponentials, using neighboring values equal to the central value plus $h$ times a forward difference. The coframe divided by $h$ is a smooth stencil of transported rescaled fluxes and holonomies by differentiating the volume formula. For an integrated sum with cell factor $h^3$, transfer each difference on a variation to the coefficient with the opposite difference by periodic summation by parts. The derivative divided by $h^3$ is then the continuum variational derivative plus $O(h)$ with bounded finite differences of any fixed order. The rule applies again to the summed Poisson bracket because its local coefficients are obtained by the same smooth products, shifts and differences. This proves the edge extrinsic-curvature estimate $K_I=hK^{\rm continuum}_I+O(h^2)$ used in (3). The estimates on (2) justify these stencil operations even after exact Gauss correction.

## 4. Gauge-invariant packets at fixed mesh

For fixed $n$ a skeleton packet of width $\sqrt b$ on the gauge quotient suffices. Use the two root loops to avoid any singularity of the quotient even when the classical connection is reducible. Choose their group coordinates in a small open set of noncommuting pairs, giving a local internal frame from their two nonparallel axes. Parallel transport along a fixed spanning tree fixes the other frames. The simultaneous center acts trivially. Work in this smooth gauge chart, lifting the final wave function invariantly. We give details to ensure the marker loops do not smuggle in classical Gauss momentum or disappear under graph reduction.

At fixed marker coordinates modulo conjugation, use a smooth compact packet of width $\sqrt b$ in the remaining skeleton coordinates in the chart, centered at the prescribed holonomies, with phase the prescribed linear covector divided by $b$. This covector descends from the edge fluxes (using symplectic units $\kappa\gamma$) because (2) annihilates the gauge directions. The marker covectors can be taken zero. In the chart the lifted packet may equivalently be written using the skeleton holonomies in the marker frame and on a tree gauge slice. Its phase therefore has precisely the desired skeleton covectors at the center, since the original covector is horizontal. The packet is normalized with the smooth quotient density.

Choose the marker factor with compact support in this chart and zero projection on spin zero of each marker separately. For example in the full variables localize in the **two independent trace angles** of the markers away from $0,\pi$, multiplying by smooth one-variable functions each with vanishing integral against the radial Haar density. Use the nonparallel unit axes alone for the frame and localize their relative angle smoothly. None of the remaining factors depends on the two trace angles. Each marker Haar average therefore vanishes even with all other variables fixed. This gives the required nonzero-spin support without any rapidly varying marker phase. Gauge changes of the frame give a simultaneous rotation of the prescribed skeleton and loop coordinates.

For an optional circuit use the normalized real factor
$$
       \psi_y(U)=\frac{1+c_y\,y\cdot f(U)}
                       {\sqrt{1+c_y^2|y|^2}},\qquad
       c_y=\frac1{1+\sqrt{1-|y|^2}},\quad y=Y_{v,IJ}
                                                                    \tag{4}
$$
in the chosen frame at that vertex. The target curvature is $O(h^2)$, so take $n$ sufficiently large. The Haar law of $f$ is that of twice the three vector coordinates of a uniform point on $S^3$. Its first and third moments vanish and $\int f_i f_j=\delta_{ij}$. Thus (4) has $\langle f\rangle=y$ **exactly**. Its signal is the cross term between the absent slot and spin $1/2$. Use the product over all slots. This is a normalized state conditional on the frames, and uses only ordinary spin networks. It need not be sharply localized in any individual new holonomy.

Here is the fixed-mesh semiclassical estimate, writing $\Psi_{n,b}$ for the normalized state and $Z$ for the collection of independent empirical means of the $f$'s in (4):
$$
  \lim_{b\downarrow0}\langle\Psi_{n,b},\widehat{\mathcal M}_b^j\Psi_{n,b}\rangle
        =\mathbb E\left[\left(\sum_v R_v(Z)^2/V_v\right)^j\right],
                               \qquad j=1,2 .                      \tag{5}
$$
All right-hand skeleton quantities are classical graph symbols. To justify (5), first use polynomials in smooth multiplications and scaled invariant derivatives. The product rule gives their classical symbols and the canonical Poisson bracket for commutators divided by $ib$ between scalar symbols, also entrywise for an edge matrix and a scalar. On the packet the scaled derivatives hitting a nonoscillatory factor, including the frame dependence of (4), give vanishing errors at fixed $n$. The zero-momentum loop factors are integrated exactly. On the lifted gauge orbit the scalar symbol is invariant.

The nonpolynomial volume factors can be treated without assuming global ellipticity. For each signed triple operator $q_v$ under the absolute value its classical value $q_{v,0}$ is separated from zero at fixed mesh. Taylor expand the volume and regulated inverse-volume functions about $q_{v,0}$ through any fixed high order. On the full real axis the scalar remainder is bounded by
$$
       C_r(1+b^{-3/2}) |q-q_{v,0}|^{r+1}
$$
for sufficiently large Taylor order $r$. Use smoothness near the center and the crude inverse bound elsewhere. On the packet, and after any fixed products of scaled polynomial operators, $\|(q_v-q_{v,0})^{r+1}u\|=O(b^{(r+1)/2})$. Indeed remove the linear phase on the gauge chart and scale the packet coordinates by $\sqrt b$. The constant term of the centered symbol vanishes on the entire lifted center. Each centered differential operator supplies at least one power of $\sqrt b$ on the fixed smooth envelopes. This works with any fixed number of additional scaled derivatives. Powers of the scaled sum of edge Casimirs commute with the volume calculus, so the spectral remainder estimate holds also in the needed scaled Sobolev norms. Replace factors from right to left in the finite expression, taking the order high enough to beat all explicit inverse powers of $b$ from the remaining factors. The nested commutator symbols use only finitely many derivatives at the center, all unchanged by the Taylor replacements. The same centered-power estimate for the nonzero individual skeleton Casimirs makes the zero-spin projections negligible to arbitrary order. This proves (5).

At fixed mesh and fixed $b$, the resulting smooth vectors are in the domains of the moments used here. One may also use normalized finite-spin truncations throughout, with error tending to zero for each chosen packet: smoothness on the compact group gives rapid decay of coefficients, and all finite products in (1) have polynomial spin-block growth with bounded spin changes at fixed mesh. This justifies use of the Friedrichs realization without a separate domain assumption.

## 5. Refinement, variance, and a single fixed operator

Put $M_n(Z)=\sum_v R_v(Z)^2/V_v$. The empirical error $Z-Y$ per wedge has $L^4$ norm at most $C N^{-1/2}$: expand the fourth moment of the sum of independent bounded centered variables, in which only pairings and the same-index fourth powers survive. The classical coframe is $O(h)$ and the curvature term is linear, so
$$
 \|R_v(Z)-R_v(Y)\|_4\le C h/\sqrt N .
$$
Using (3), $V_v\ge c h^3$, and the triangle inequality over $h^{-3}$ vertices gives
$$
 \|M_n(Z)-M_n(Y)\|_2
        \le C\left(\frac{h^{-2}}{\sqrt N}+\frac{h^{-4}}N\right)
        =O(h^2).
$$
No independence across vertices is needed in this last step. Equation (3) gives $M_n(Y)=\mathcal M[A,E]+O(h)$ by a Riemann sum. Thus the classical random-symbol first moment tends to the required value and the variance tends to zero. The fourth-moment estimate is what allows the square in (1).

For each $n$, choose an integer $m_n\ge n$ large enough that (5) at $b_n=m_n^{-2}$ differs from its respective limits by at most $1/n$ in each of the two moments, also allowing finite-spin approximation. The least sufficiently large integer, or any larger one with these errors, can be used. The diagonal sequence gives the ordinary correspondence-limit result. Constants in the fixed-mesh estimates have not been presumed uniform in the number of optional circuits.

**Now keep the actual operator fixed.** On a single component the following matrix identity is exact:
$$
                 \widehat{\mathcal M}_b=b^{-1/2}\widehat{\mathcal M}_1 .
$$
Indeed $V_v$ scales as $b^{3/2}$, $e_I$ as $b^{1/2}$, $B$ as $b$, $K_I$ as $b^0$ and $R_v$ as $b^{1/2}$. The regulated inverse contributes $b^{-3/2}$. The same identity holds for the positive realizations by rescaling forms.

For parameter $t>0$ take $n=\lceil 1/t\rceil$ for small $t$ and use the block with this $n$ and $m=m_n$. Put the single-component vector just constructed at $b_n$ on each of its $m_n$ distinguished components, in their canonical graph identifications. Take the tensor product. This is a normalized vector in $\mathcal H_{\rm diff}$ and the operator used on it is always (1) at **$b=1$**. On this vector, by additivity and independence,
$$
 \begin{aligned}
 \langle\widehat{\mathcal M}_1\rangle_{\rm product}
    &=m_n\sqrt{b_n}\,\langle\widehat{\mathcal M}_{b_n}\rangle_{\rm single}
          \ \longrightarrow\ \mathcal M[A,E],\\
 \operatorname{Var}_{\rm product}\widehat{\mathcal M}_1
    &=m_n b_n\,\operatorname{Var}_{\rm single}\widehat{\mathcal M}_{b_n}
          \ \longrightarrow\ 0 .
 \end{aligned}
$$
The use of the component mark changes no local matrix elements. This proves only the two fixed-operator moment limits. In fact the same vector evaluated at $b=1$ has single-component volume multiplied by $b_n^{-3/2}=m_n^3$. Summing the $m_n$ components produces a factor $m_n^4$, preventing the claimed interpretation as approximants to a single geometry. It is a construction for this observable. In particular total volume in the replicated vector need not approach the classical volume in fixed Planck units. For geometric correspondence on one refining mesh it is the preceding small-area version that samples the original fluxes. Neither result says that all graph-changing quantizations have the property.

## Context and scope

[Algebraic Quantum Gravity II](https://arxiv.org/abs/gr-qc/0607100) and the [dynamics survey](https://arxiv.org/abs/2303.18172) give the background to the question. Relevant progress includes [graph coherent states](https://arxiv.org/abs/2004.08876), [the Fock structure of the diffeomorphism quotient](https://arxiv.org/abs/2302.03612) and [computations of graph-changing dynamics](https://arxiv.org/abs/2412.20257). Here the loop multiplicity and the factor with both zero and nonzero spin give a direct concentration estimate for the particular Master Constraint. The proof is for compact toroidal space with no matter or cosmological term. It does not extract a physical inner product for the kernel, a constraint algebra, or long-time evolution of the packets.
