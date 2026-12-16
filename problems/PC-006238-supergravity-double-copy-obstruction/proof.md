# PC-6238 · Tree-level double copies of a fixed analytic supergravity

**Qingyun Qian · Partial result · Revision of [#1631](https://github.com/OpenRSI-Foundation/physics-commons/issues/1631)**

The main result is Theorem 3. One explicit analytic supergravity excludes all finite algebraic constructions defined in §4, irrespective of their size. Section 4.4 extends the obstruction to a class of massless copies with infinitely many higher-dimension interactions. Theorems 1 and 2 are independent four-point tests with different hypotheses. The earlier claim of a disproof for arbitrary local factors and projections is withdrawn. The unrestricted problem remains open here.

## 1. A common target

### 1.1. Model 1A

Use four-dimensional $\mathcal N=1$ Poincaré supergravity with one Abelian vector multiplet and one neutral chiral multiplet. In Planck units take $K=z\bar z$, $W=0$, no Fayet–Iliopoulos term, and a holomorphic gauge kinetic function
$$
f(z)=1+\sum_{k\ge2} c_{k+2}z^k/k!,\qquad c_4\ne0 .
$$
Work on a neighborhood of zero with $\operatorname{Re} f>0$. The standard two-derivative supergravity action (see Plauschinn, below) gives, in signature $(+---)$ with curvature convention chosen for the healthy Einstein term,
$$
\mathcal L_{\rm bos}/\sqrt{-g}=
-\tfrac12 R+\partial_\mu z\,\partial^\mu\bar z
-\tfrac14\operatorname{Re} f\,F_{\mu\nu}F^{\mu\nu}
+\tfrac14\operatorname{Im} f\,F_{\mu\nu}{}^\star F^{\mu\nu}.
$$
Equivalently the vector terms are $-\tfrac14 f(F^+)^2-\tfrac14\bar f(F^-)^2$ for $F^\pm=(F\pm i{}^\star F)/2$. The F and D auxiliary sources vanish in the vacuum. The potential vanishes identically, the scalar metric is one and $f(0)=1$. At $z=0$ there is an unbroken, perturbatively unitary Minkowski vacuum with massless gravity, vector and chiral multiplets. Section 4 specifies the **same single function** for every test and proves positivity on an explicit disk.

### 1.2. Required four-point data

Choose the convention where the positive-helicity photon has dotted field strength and selects the holomorphic interaction (complex conjugate all labels if needed). Let $S$ be the scalar state paired with that interaction. The $z^2(F^+)^2$ vertex produces
$$
M(A^+,A^+,S,S)=\text{const}\cdot c_4[12]^2,\qquad \text{const}\ne0 .
$$
There is no cancellation from exchange. The only minimal photon cubic with bosons comes from the Maxwell stress tensor, which in spinor notation is proportional to $F_{\alpha\beta}\bar F_{\dot\alpha\dot\beta}$ and needs opposite chiralities. There is no charged matter and $f'(0)=0$. Thus neither $A^+A^+$ nor $A^+S$ sources a cubic, including in the elastic comparisons below. Bosonic external trees cannot exchange a lone fermion. This also fixes the homogeneous momentum degree of the nonzero target at two.

## 2. Theorem 1. A four-fermion obstruction using two elastic residues

Write $A=A^+$ and denote its CPT partner by $A^c$. Let $S$ denote the outgoing scalar **selected by the nonzero contact** $c_4[12]^2$, with conjugate $S^c$. This convention avoids an ambiguity from interchanging a scalar field and its outgoing particle. Model 1A has
$$
M(A,A,S,S)\ne0,\qquad
\operatorname{Res}_{s=0}M(A,A,A^c,A^c)=
\operatorname{Res}_{s=0}M(A,S,A^c,S^c)=0,
\quad s=(p_1+p_2)^2 .
$$
Indeed the chiral multiplet is neutral, $f'(0)=0$, the Maxwell stress tensor pairs opposite chiralities, and no cubic couples $AS$ to a single particle.

**Claim and scope.** These data are incompatible with a massless four-point graph double copy satisfying the following hypotheses.

1. $A$ is a linear combination of $f_L^+\otimes f_R^+$ and $S$ lies in the sum of $f_L^-\otimes f_R^+$ and $f_L^+\otimes f_R^-$, with arbitrary species coefficients. Here $f^\pm$ has helicity $\pm\tfrac12$.
2. In each factor the four-fermion graphs use ordinary minimal vector currents and nonderivative Yukawa vertices, with massless propagators. The copy pairs the graphs over a single common propagator and has no independent four-fermion or double-copy contact term. The current representation must compute the copy, either directly or by a valid numerator equivalence.
3. For each exchange type the species sums glue the two vertex tensors by the same constant CPT pairing in the full graph and its crossed elastic test. The elastic pairing is positive definite. Any projection acts on the entire current contraction and preserves the exchange types $s_L\otimes s_R$, $g_L\otimes s_R$ and $s_L\otimes g_R$, where $s_{L,R}$ denotes a factor scalar. These assumptions allow non-adjoint matter and missing channels. They are stronger than matching poles alone.

**Proof.** Strip universal spinor factors from the cubic vertices. Write $C$ for the scalar-pair current sourced by $AA$. For example if $A=\sum a_{ij} f_i^+\otimes f_j^+$ then
$$
C_{mn}=\sum_{i,j,k,l}a_{ij}a_{kl}Y^m_{L,ik}Y^n_{R,jl}.
$$
Include all orientation, species and allowed projection coefficients in the currents. On the complex factorization branch $\langle12\rangle=[34]=0$ with $[12]\langle34\rangle\ne0$, the first elastic residue is, up to a common nonzero normalization,
$$
[12]^2\langle34\rangle^2\,\|C\|^2.
$$
Thus $C=0$ and the whole $s$ graph of $M(A,A,S,S)$ vanishes. The norm is of the **summed** cubic current. Individual flavor contributions may interfere.

For $S_{-+}=\sum b_{kl}f_k^-\otimes f_l^+$ the $AS_{-+}$ current is a vector times a scalar, with coefficient
$$
D_{-+,mn}=\sum_{i,j,k,l}a_{ij}b_{kl}G^m_{L,ik}Y^n_{R,jl}.
$$
The other component gives $D_{+-}$ with the vector on the right. On the same branch the vector vertex has spinor factor $[P1]^2/[12]$ and the Yukawa vertex $[12]$, with $P=-(p_1+p_2)$. These factors follow from the three little-group weights and one power of momentum per vertex. CPT gives the angle-bracket partner. Gluing the two vertices in the **second** elastic test therefore gives
$$
\operatorname{Res}_{s=0} M(A,S,A^c,S^c)\ \propto\ 
\langle3|P|1]^2\big(\|D_{-+}\|^2+\|D_{+-}\|^2\big).
$$
The common factor is generically nonzero since $\langle3|P|1]=-\langle32\rangle[21]$. Normalize the two orthogonal current spaces to absorb positive constants. Both $D$'s vanish. Positivity concerns the species metric after stripping the common kinematic factor, with complexified external momenta.

To see why this also removes the regular part, return to the ordering $(A,A,S,S)$ and set $t=(p_1+p_3)^2=\langle13\rangle[31]$. For two $S_{-+}$ legs the left current contraction is proportional to $[12]\langle34\rangle$ by the two-component Fierz identity. Longitudinal terms drop by the massless Dirac equation. The right contraction is proportional to $[13][24]$. The full $t$ graph is thus proportional to
$$
\frac{[12]\langle34\rangle[13][24]}{t}\,
\mathcal B(D_{-+},D_{-+})
=[12]^2\mathcal B(D_{-+},D_{-+}),
$$
using $\langle34\rangle[24]=\langle31\rangle[12]$. Here $\mathcal B$ is the bilinear propagator pairing, which need not be positive. This graph can indeed be regular and nonzero if only the first elastic test is imposed. The second test sets its coefficient to zero. Exchanging legs 3 and 4 gives the $u$ graph, and interchanging the factors treats $S_{+-}$. With one scalar of each type, each factor has three positive and one negative fermion helicities, so no channel can pair two Yukawa vertices or two vector currents. This exhausts the graphs under the stated hypotheses. $\square$

This argument does not classify projections that mix these sources with other product sectors, numerator representations with independent local remainders, massive exchanges, or indefinite metrics. A pole test alone cannot determine a four-point contact.

## 3. Theorem 2. A four-point obstruction for an ordinary massless adjoint KLT product

**Hypotheses.** Use four-dimensional complex on-shell momenta. Write $s_{ij}=(p_i+p_j)^2=\langle ij\rangle[ji]$. Assume a finite linear combination of ordinary adjoint products proportional to
$$
-s_{12}A_L(1,2,3,4)A_R(1,2,4,3)
$$
with momentum-independent helicity-preserving state maps. Assume both factors admit small-momentum expansions with no negative homogeneous degrees at four points. For **each zero-degree coefficient** impose the following conditions.

1. The standard four-point BCJ relations and ordering symmetries hold with consistent statistics signs. In particular $K=s_{12}s_{23} A(1,2,3,4)$ is the same up to sign using any ordering and its two adjacent invariants.
2. $K$ is a polynomial in spinor brackets. This is an explicit locality hypothesis on the ordered amplitudes. Each generic adjacent pole is at most simple, with residue given by products of massless three-point amplitudes, each homogeneous of degree one. The sum over the cut pairs opposite outgoing helicities.

Then the target in §1.2 is impossible. Higher positive powers in either factor are unrestricted. For instance the degree assumptions apply to canonical massless tree power counting with no interaction of dimension below four (§4.4), when the ordering and locality assumptions also hold.

**Proof.** At a generic four-point factorization with $\langle ij\rangle=0$ and the other two channel invariants nonzero, $[kl]=0$ on the complementary pair. The two three-point amplitudes use opposite spinor branches. A degree-one three-point amplitude built out of square brackets has sum of outgoing helicities $+1$, and an angle-bracket one has sum $-1$. This follows by uniformly scaling all spinors of the active chirality and using the little-group weights, also for ratios of brackets. Internal helicities cancel. A nonzero residue thus requires $\sum_i h_i=0$ in that gauge factor.

Suppose $\sum_i h_i\ne0$. On each of the six generic loci $\langle ij\rangle=0$, write $K$ in an ordering with $i,j$ adjacent. The vanishing residue implies $K=0$ there. This step alone would leave room for rational regular terms. To finish, assemble the undotted spinors into a rank-two matrix with four columns. Momentum conservation says the rows of the dotted matrix span the orthogonal complement for generic rank two. Thus
$$
[ij]=\tau\,\epsilon_{ijkl}\langle kl\rangle
$$
for the complementary pair in either order, with no summation and a common nonzero $\tau$. Conversely every such undotted matrix and nonzero $\tau$ arises by choosing a basis of the complement and adjusting its determinant. The generic points used above have just one vanishing undotted minor.

Each bracket has momentum degree one. Substitute the complementary minors into the homogeneous degree-four polynomial $K$. The resulting polynomial in the eight undotted entries and $\tau$ has degree eight in those entries. It vanishes on a dense open subset of each of the six determinantal hypersurfaces. In the polynomial ring over $\mathbb C$ the six minors are distinct nonassociate irreducibles (each is a generic two-by-two determinant). Each therefore divides the polynomial. Their product has degree twelve in the undotted entries, forcing the polynomial to vanish. Hence a nonzero degree-zero factor requires vanishing helicity sum.

Under $p_i\mapsto\lambda p_i$ the KLT prefactor has degree two. Only the two degree-zero coefficients can contribute to degree two. Both have zero helicity sum if nonzero, while the required external helicities $(+1,+1,0,0)$ sum to two. Constant helicity-preserving superpositions cannot change that conclusion. $\square$

**Boundary of the result.** This replaces the previous higher-derivative classification. Negative-degree pieces can pair with positive ones. A dimension-five $\varphi^2\psi^2$ vertex in a non-adjoint channel, a relevant scalar cubic paired with a dimension-five interaction, massive exchange, modified KLT kernels, or a ghost prescription outside these factorization assumptions need separate analysis. Neither this theorem nor finite field content alone excludes them. Theorem 3 has its own hypotheses and is not used in this proof.

## 4. Theorem 3. One analytic supergravity against all finite algebraic constructions

**Statement.** In Model 1A take the chiral multiplet neutral, set $\kappa=1$ by choice of units, and take $M=\infty$. Write $\ell_j$ for the $j$-th prime. The **single** choice
$$
f(z)=1+\sum_{k=2}^\infty c_{k+2}\frac{z^k}{k!},
\qquad c_{k+2}=\exp(-\sqrt{\ell_{k-1}})
\tag{4.1}
$$
has no tree double copy in the finite algebraic class defined below, for any finite numbers of left and right states. A separate almost-everywhere statement covers countable collections of finite-dimensional locally Lipschitz families.

**Class and scope.** Let $\mathbb A=\overline{\mathbb Q}\subset\mathbb C$. For each proposed construction allow any finite list $t=(t_1,\ldots,t_D)$ of real numbers, fixed across **all** multiplicities. Include the real and imaginary parts of all input constants, couplings, masses, vacuum data, representation matrices, normalizations, state identifications, continuous projection matrices and any signed internal-state weights. Require the regular stripped tree amplitudes at algebraic external data to be algebraic over $\mathbb A(t)$. The integer $D$ can grow without bound from one construction to another.

For example, finite polynomial Yang–Mills–matter actions, including the usual power-counting renormalizable ones, with rational tree double-copy operations and fixed linear state maps have this property. At each multiplicity tree diagrams use finitely many tensor contractions and propagators. Solving a consistent linear system for numerators amounts to algebraic elimination if the output is independent of the free generalized gauge choices, or those choices are themselves algebraic in the data. A rational expression regular only after cancellation is evaluated by continuation. In a rational on-shell chart one can expand along a generic line of algebraic direction through the point and take its constant Laurent coefficient. Such a chart here follows by writing massless momenta as spinor pairs and solving momentum conservation for two dotted spinors using the independent undotted spinors of the incoming pair. The line can avoid any finite list of nonzero denominators away from the point, since their first nonzero homogeneous terms cannot vanish in every algebraic direction. Physical polarizations can be continued in a regular local gauge. This allows spurious singularities and cancellations between diagrams.

This hypothesis concerns the total data used to produce the amplitudes. A two-derivative restriction alone gives **no** finite bound on the number of couplings. Section 4.4 treats some such infinite towers separately. Even one scalar can enter a gauge kinetic function $h(\varphi)F^2$ with infinitely many free Taylor coefficients. This finite-data argument leaves unrestricted functions, new independent contact data or projections at each multiplicity, and general kernels outside the stated hypotheses open. It requires no positivity argument about internal states.

### 4.1. Convergence and a sequence of observables

For any real $0<c_{k+2}<1$ the series is entire. On the scalar chart $|z|<1/2$,
$$
|f(z)-1|\le e^{1/2}-1-\tfrac12<1.
$$
Thus $\operatorname{Re} f>0$ throughout the chart. The canonical scalar metric, $W=0$, neutrality and vanishing FI term give a positive kinetic metric and zero potential there. This is a local two-derivative theory about the same unbroken Minkowski vacuum $z=0$ for every sequence. Global positivity on the whole complex plane is unnecessary. At fixed tree multiplicity only a finite jet of the action contributes.

For $k\ge2$ take all momenta outgoing in signature $(+---)$, with two photons of momenta $p_1,p_2$ and $k$ scalars of momenta $q_j$,
$$
p_1=(-1,0,0,-1),\qquad p_2=(-1,0,0,1),\qquad
q_j=\tfrac2k\big(1,\cos(2\pi j/k),\sin(2\pi j/k),0\big),\quad 0\le j<k.
$$
These are algebraic null vectors summing to zero by the roots-of-unity sum. Every proper factorization channel with at least two legs on either side is off the massless pole. A sum of two or more distinct outgoing scalar momenta is timelike. The case with both photons follows by complementation. With one photon and $1\le m<k$ scalars the energy has modulus $|2m/k-1|<1$ while the longitudinal momentum has modulus one.

Let $\mathcal M_k$ be the canonically normalized tree amplitude tensor at those momenta with the momentum delta function stripped. Define
$$
I_k=\sum_{a,b\in\{x,y\}}\ \sum_{s_0,\ldots,s_{k-1}\in\{X,Y\}}
\left|\mathcal M_k(a,b;s_0,\ldots,s_{k-1})\right|^2,
\qquad z=(X+iY)/\sqrt2 .
\tag{4.2}
$$
Here $x,y$ denote unit transverse linear photon polarizations. The sum is over complete orthonormal physical one-particle bases for the spin-one and spin-zero legs, with the distinct external momenta kept labeled. These are the full photon and scalar spaces of Model 1A. Consequently $I_k$ is unchanged by unitary basis changes on any leg, including helicity phases and rotations of the scalars. It is also invariant under regular invertible local field redefinitions describing the same vacuum. By the tree equivalence theorem, LSZ amputation retains the one-particle overlap of each interpolating field. At tree level a nonlinear insertion has at least two outgoing branches and cannot supply an isolated external one-particle pole without a loop or tadpole. All proper subchannels here are regular. Linear overlaps, including derivative factors evaluated on shell, reduce to changes of orthonormal basis after residue normalization. Thus (4.2) concerns the S-matrix itself and requires no invariant separation into contact and exchange terms.

### 4.2. Triangular dependence and algebraic independence

Use the bosonic Einstein-frame action of §1.1 to compute (4.2). A tree with only bosonic external legs has no internal fermion lines, since any nonempty internal fermion subgraph would have even degrees and contain a cycle. After auxiliary elimination the only bosonic dependence on $f$ is in the two gauge kinetic terms. A vertex involving $c_{j+2}$ has at least $j+2$ legs. For a connected tree with $k+2$ external legs, after absorbing quadratic terms in the propagators,
$$
\sum_{\text{vertices }v}(\operatorname{valence}(v)-2)=k .
$$
Thus $j>k$ cannot contribute, and $j=k$ can enter only in the single vertex with exactly two photons and $k$ scalars. At the chosen data each tensor component therefore has the form
$$
\mathcal M_k=B_k c_{k+2}+C_k(c_4,\ldots,c_{k+1}),
$$
with $B_k$ algebraic and $C_k$ polynomial over $\mathbb A$. Indeed the free propagators do not depend on any $c_j$ and all lower vertices at this order are polynomial in the earlier real coefficients. This calculation retains every lower-order exchange diagram.

For the all-$X$ component and both polarizations along $x$, differentiating $z^k/k!$ gives $2^{-k/2}$. The Maxwell contraction gives
$$
\left|(p_1\cdot p_2)(\epsilon_1\cdot\epsilon_2)
 -(p_1\cdot\epsilon_2)(p_2\cdot\epsilon_1)\right|=2.
$$
So $|B_k(x,x;X,\ldots,X)|=2\,2^{-k/2}$. In fact, for any scalar assignment the scalar derivative is $i^{\#Y}2^{-k/2}$. Even $\#Y$ selects the Maxwell contraction and odd $\#Y$ the dual contraction $\pm\det(p_1,\epsilon_1,p_2,\epsilon_2)$. Each has precisely two polarization pairs of modulus two, parallel for the former and orthogonal for the latter. Hence
$$
I_k=b_k c_{k+2}^2+d_k(c_4,\ldots,c_{k+1})c_{k+2}
       +e_k(c_4,\ldots,c_{k+1}),\qquad
b_k=\|B_k\|^2=2^k\cdot2\cdot4\cdot2^{-k}=8 ,
\tag{4.3}
$$
where $d_k,e_k$ are real polynomials over $\mathbb A$. Only $b_k>0$ is needed.

Every finite prefix of the coefficients in (4.1) is algebraically independent over $\mathbb A$. Indeed the square roots of distinct primes are linearly independent over $\mathbb Q$. Inductively, the field generated by the first $r$ roots has the squarefree monomials in those roots as a basis and admits all independent sign changes. If it contained a square root of the next prime, that element would be a simultaneous eigenvector of the sign changes, hence a rational multiple of one basis monomial since their characters are distinct. Squaring contradicts the odd valuation at the next prime. This proves the induction by adjoining the new root. The Lindemann–Weierstrass theorem now applies. Distinct monomials in the $c_j$ are exponentials of distinct algebraic numbers, linearly independent over $\mathbb A$.

By (4.3), $c_{k+2}$ is algebraic over the field generated by $I_k$ and the preceding coefficients over $\mathbb A$. Induction gives, for each $K\ge2$,
$$
\operatorname{trdeg}_{\mathbb A}\mathbb A(I_2,\ldots,I_K)
=\operatorname{trdeg}_{\mathbb A}\mathbb A(c_4,\ldots,c_{K+2})=K-1.
$$
This proves algebraic independence of **on-shell invariants**, even though a quadratic equation need not determine a coefficient uniquely. In any finite algebraic construction all $I_k$ would be algebraic over $\mathbb A(t)$, since this base field is closed under complex conjugation. Its transcendence degree is at most $D$. Taking $K=D+2$ is impossible. Only the length of the diagnostic prefix depends on the proposed copy. The action (4.1) was fixed before any choice of factors, groups, representations or projections. $\square$

### 4.3. Countable union for more general finite-dimensional families

Fix any countable catalogue of templates, allowing countably many charts per template. This includes all finite pairs $(N_L,N_R)$, finite discrete group and representation labels and finite lists of interaction and projection types specified by finite strings. Continuous group data and representation entries, when needed, are coordinates along with all continuous couplings and state maps. In a chart with parameters in a subset of $\mathbb R^D$ assume that the output $(I_2,\ldots,I_{D+2})$ is locally Lipschitz in these parameters, allowing separate charts for different regularity strata. This accommodates smooth dependence beyond algebraic operations. Constraints such as pole consistency may restrict the parameter domain arbitrarily.

The image of each such chart is Lebesgue null in $\mathbb R^{D+1}$. On bounded pieces with a fixed Lipschitz bound, covering the domain by $O(\epsilon^{-D})$ cubes of side $\epsilon$ covers its image by balls of radius $O(\epsilon)$, of total volume $O(\epsilon)$. Countably many such pieces suffice by second countability.

Choose the real $c_j$ independently and uniformly on $(0,1)$ once for the whole series. For every $D$, (4.3) gives a triangular polynomial map from the first $D+1$ coefficients to the first $D+1$ invariants. Its Jacobian determinant is
$$
\prod_{k=2}^{D+2}\big(2b_kc_{k+2}+d_k(c_4,\ldots,c_{k+1})\big),
$$
a nonzero polynomial. Off its null zero set the inverse function theorem gives a countable cover by local diffeomorphisms. Hence the distribution of this invariant prefix is absolutely continuous. Matching any given chart has probability zero. Pulling these events back to the same infinite product space and taking the countable union still gives probability zero, even with unbounded $D$ across charts. Almost every **single** analytic Model 1A in this family defeats every member of that catalogue at once. The explicit sequence (4.1) is proved to work for the algebraic class. No assertion about that particular sequence against all nonalgebraic charts is needed or implied.

### 4.4. A soft-scaling corollary for infinitely many gauge interactions

The explicit theory (4.1) also obstructs a class in which the **full** gauge-theory inputs may have infinitely many independent couplings. Assume finite massless field content in four dimensions, canonical massless propagators and interaction monomials of canonical dimension at least four about the chosen vacuum. Allow arbitrarily many higher-dimension operators with a regular tree expansion at small momenta. Assume the massless external amplitudes are combined by a fixed bilinear kernel, with momentum-independent external maps, whose expansion at $p_i\mapsto\lambda p_i$ starts at degree at least $2(n-3)$ at $n$ points. Require the coefficient at that degree to use only finite algebraic data in the sense of §4. This includes the usual massless polynomial KLT kernel (a product of $n-3$ Mandelstam factors in each term).

With momenta scaled uniformly and external spinors scaled by $\lambda^{1/2}$, a tree in either factor has weight
$$
4-n+\Delta,\qquad \Delta=\sum_v(\dim\mathcal O_v-4)\ge0.
$$
Indeed, writing $r_v$ for the derivative count, $I_b,I_f$ for internal boson and fermion lines and $E_f$ for external fermions, direct power counting gives $\sum_v r_v-2I_b-I_f+E_f/2$. Counting each bosonic field with dimension one and each fermionic field with dimension $3/2$, and using $I_b+I_f=V-1$, gives the displayed expression. Every purely bosonic tree of Model 1A has degree $2V-2(V-1)=2$. Thus the only terms that can match it are the degree-$2(n-3)$ kernel and $\Delta_L=\Delta_R=0$, since
$$
(4-n)+(4-n)+2(n-3)=2.
$$
Equality of full trees at all momenta implies equality of this coefficient. Only dimension-four vertices enter it. There are finitely many such tensors for finite field content, so this coefficient already contradicts §4.2. The argument applies even to arbitrary analytic scalar-dependent gauge kinetic functions under these assumptions.

The same argument applies if extra massive fields admit a regular low-energy tree expansion into light-field vertices satisfying the same dimension bound and the kernel still obeys the stated soft bound. This follows by Taylor expanding each heavy propagator about zero momentum and contracting each connected heavy subtree to a local vertex. The dimension-four effective couplings can themselves be included in the finite parameter list. The corollary does not assume these properties of general massive kernels. Relevant interactions, in particular nonderivative massless scalar cubics, can have $\Delta<0$ and invalidate this reduction.

The required kernel scaling also follows for massless cubic-graph double copies with momentum-independent color relations and a representation-independent bilinear graph sum. To see this, let $D(p)$ be the diagonal matrix of inverse products of the $n-3$ propagator denominators on each graph. On each side write $A=C D(p)N$, where $C$ expresses graph colors in a fixed basis, and impose homogeneous color-duality relations $R N=0$ with constant $R$. Assume consistency and independence of the final sum under all solution choices of these linear systems. At generic fixed $p$, a linear right inverse on the image produces a particular solution $N(\lambda p)=\lambda^{2(n-3)}L(p) A(\lambda p)$, since $D(\lambda p)=\lambda^{-2(n-3)}D(p)$. The matrix $L(p)$ follows from a nonsingular minor and uses only algebraic operations. Inserting these solutions on both sides of a graph sum with one $D(\lambda p)$ and fixed state weights gives exactly the required kernel degree. This argument does not require adjoint matter, but it does require the stated linear-system and independence properties.

For ordinary canonical massless Yang–Mills–matter fields in a linearly realized unbroken gauge symmetry, the dimension bound follows if the scalar potential has a local minimum at the vacuum. In the gauge-invariant action a vertex of valence at least three and dimension below four can only be a derivative-free bosonic cubic. Lorentz invariance leaves a scalar cubic or $A_\mu A^\mu\varphi$. The latter is absent for unbroken gauge generators. In a covariant scalar kinetic term the gauge-field mass tensor is proportional to the scalar metric paired with two infinitesimal gauge variations of the scalar background. Both variations vanish at the unbroken vacuum, so its first derivative vanishes there as well. Gauge field strengths generate no $A^2\varphi$ term without derivatives. Finally the Hessian of the potential vanishes on the massless scalar directions. A nonzero cubic along any such direction would lower the potential on one side of the vacuum, and polarization then gives a zero cubic tensor on the massless subspace. This stability hypothesis should not be imposed silently on formal tree amplitudes of theories with scalar cubic interactions.

## References

- E. Plauschinn, [*Non-geometric backgrounds in string theory*](https://arxiv.org/abs/1811.11203), discussion of four-dimensional N=1 supergravity around Eqs. (8.29)–(8.30) and the bosonic action.
- Z. Bern, J. J. Carrasco, M. Chiodaroli, H. Johansson and R. Roiban, [*The Duality Between Color and Kinematics and its Applications*](https://arxiv.org/abs/1909.01358), background on BCJ relations and double copies.
- J. C. Criado and M. Pérez-Victoria, [*Field redefinitions in effective theories at higher orders*](https://arxiv.org/abs/1811.09413), JHEP 03 (2019) 038, §2, especially the discussion of LSZ and Eq. (2.6).
- Mathlib, [*The Lindemann–Weierstrass theorem*](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/Transcendental/Lindemann/Basic.html#Complex.algebraicIndependent_exp), theorems `Complex.linearIndependent_exp` and `Complex.algebraicIndependent_exp`.
- N. E. J. Bjerrum-Bohr, P. H. Damgaard, T. Søndergaard and P. Vanhove, [*The Momentum Kernel of Gauge and Gravity Theories*](https://arxiv.org/abs/1010.3933), Eqs. (1.1) and (2.16) in the field-theory limit.
