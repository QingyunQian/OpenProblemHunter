# Spacelike gluing and compact interior graviton pairs on a collapse slice

## 1. Data, cut and gauge

Fix smooth background Cauchy data for Einstein gravity with minimally coupled scalar matter on the complete one-ended collapse slice of the question. The argument allows any number of such scalars and extends to canonical matter with the same local first-class properties. The slice need not be stationary. Work at first order in the canonical perturbations
$$z=(q_{ij},p^{ij},\varphi^A,\pi_A),$$
with momenta densities. Use smooth data, smooth gauge parameters and the ADM symplectic form
$$\omega_R(z,z')=\int_R(q_{ij}p'^{ij}-q'_{ij}p^{ij}+\varphi^A\pi'_A-\varphi'^A\pi_A).$$
For example take asymptotically Cartesian data with the usual even leading $1/r$ metric and odd $1/r^2$ momentum, remainders and their derivatives one order faster, and compact perturbations of matter at infinity. The potentially logarithmic pairing integrates to zero on each asymptotic sphere by parity. Take compact smearings and any proper zero-boundary-term smearings preserving the chosen falloff. Do not quotient charged asymptotic symmetries by convention. Other differentiable asymptotic sectors work with their own outer symplectic and charge terms assigned solely to the exterior. There is no second asymptotic matching condition.

Write $P$ for the derivative of the Hamiltonian and momentum constraint densities and $Gf=JP^* f$ for infinitesimal lapse-shift gauge action, with $J(q,p)=(p,-q)$ in dual canonical coordinates. The adjoint is formal in the bulk. Then
$$PG=0,\qquad \omega_R(Gf,z)=\int_R f\cdot Pz+b_R(f,z).$$
The first identity follows by differentiating the first-class generators along their gauge flow at the background solution. The second is integration by parts. For an explicit implementation write
$Pz=A^{ij}\partial_i\partial_j z+B^i\partial_i z+C z$
in a smooth common coordinate collar with $A^{ij}=A^{ji}$. With the oriented surface density $n_i$, the inner boundary term is
$$
 b_R=\int_{\partial R} n_i
 \left[\partial_j(f^T A^{ij})z-f^TA^{ij}\partial_j z-f^T B^i z\right].
$$
Here coefficients include density factors. The notation uses the common collar trivialisations. The equality follows from two integrations by parts and gives an unambiguous global definition through the previous equation. These formulas include matter and the background extrinsic curvature.

Cut along the two-surface $S$ into closed sides $R_\pm$. Choose a single signed transverse coordinate $s$ and a common bundle frame on the collar. Introduce the **extended side spaces**
$$E_\pm=\{Pz_\pm=0\}/G\{f_\pm:j^\infty_S f_\pm=0\}.$$
They keep the frame changes induced by arbitrary boundary jets of lapse and shift, including normal displacements. Their Hamiltonians on the constrained side are the $b_\pm$. Zero jets are divided out, so both the data jets and the side symplectic forms descend. The spaces may still have null directions. This realization keeps the edge modes as unfactored gauge transformations. Explicit frame coordinates can instead be used: take any boundary jet $e_\pm$ and a smooth extension $L_\pm e_\pm$ cut off in the collar. Represent data by $z_\pm=z_\pm^0+G L_\pm e_\pm$ with the redundancy $(z^0,e)\mapsto(z^0-G L_\pm d,e+d)$ and with flat gauge divided out. Borel extension supplies such extensions, whose differences are flat at $S$. Pull back $\omega_\pm$ using this formula, including the edge-edge term $\omega_\pm(G L e,G L e')$. The latter can be nonzero on one side.

## 2. The gluing theorem

Form $D\subset E_-\oplus E_+$ by the matching equations
$$
 \partial_s^m (z_-^0+G L_- e_-)|_S
 =\partial_s^m(z_+^0+G L_+ e_+)|_S,\qquad m\ge0, \tag{1}
$$
for **all** metric, momentum and matter components. These strong conditions specify the smooth phase space. Outward normal derivatives instead have alternating signs. They match all radiative data and momenta, and automatically imply $b_-+b_+=0$ for equal gauge jets. Finite charge matching alone misses even high normal derivatives of radiation. Divide $D$ by the common frame change $G L_-d\oplus G L_+d$, denoted $H$. Stabilizers act trivially. This is a null action on $D$ by the boundary formula, including cancellation of any central pairing.

The resulting presymplectic space is canonically the global constrained data modulo proper gauge. Indeed restriction lands in $D$ and is onto by smooth gluing in the fixed collar. No surface source occurs. Two gauges flat on the cut glue to a smooth global gauge. A global proper gauge is exactly a pair of flat gauges plus extensions of the same jet. This proves the kernel assertion too. The integrals add because the cut has measure zero. In particular the proof needs no inverse elliptic constraint operator and no assumption about absence of Killing initial data. If there are further null vectors, choose their character (zero below) for the radiative representation. Retaining the centre instead gives superselection sectors. Define $V=D/\operatorname{rad}(\omega_D)$ for the zero character. Passing to this space includes the quotient by $H$.

## 3. From the two sides to a Hilbert space

Here are quantum instructions that avoid multiplying distributions imposing (1). Use the Weyl algebras of the **extended**, possibly presymplectic, sides with
$W(z)W(w)=\exp(-i\omega(z,w)/2)W(z+w)$ and $W(z)^*=W(-z)$. Initially work with finite linear combinations of Weyl symbols. In the product retain the subalgebra spanned by
$$W_-(z_-)\otimes W_+(z_+),\qquad (z_-,z_+)\in D.$$
Impose $W(d)=1$ for $d$ in the radical of the restricted pairing. This includes diagonal edge gauges. The quotient is precisely the Weyl algebra of $V$: the multiplication phases descend and differences within a coset generate exactly the stated ideal, as seen by choosing one symbol per coset. Thus it is a matching and quotient product. Quantum reduction takes place before Hilbert completion, without assuming a tensor factorization of physical normal states.

For clarity, a positive regular completion always exists. Pick a real linear section of $V$ into matched representatives and a positive inner product $\mu$ there with $|\omega(v,w)|\le2\sqrt{\mu(v,v)\mu(w,w)}$. For compact data use half the canonical sum of squared norms after fixing a background fibre metric and identifying densities by a positive density. For the asymptotic class above, include the $L^2(S^2)$ norms of the leading coefficients and exterior $L^2$ norms of the subtracted remainders weighted by multiplying the metric remainder by $r^{1/4}$ and the momentum remainder by $r^{3/4}$. The leading-leading term vanishes by parity. Pair the $1/r$ metric with $r^{-3/4}$ and the $1/r^2$ momentum with $r^{-1/4}$ in the dual estimates. Both are square integrable outside a ball. Increase the overall norm by a constant. Equivalently use a physical quasifree covariance satisfying this inequality.

Complete the span of vectors $|v\rangle$ in the kernel
$$
 \langle v|w\rangle=\exp[i\omega(v,w)/2-\mu(w-v,w-v)/2].
$$
It is positive because $\mu+i\omega/2$ is positive on the complexification (use the inequality on real and imaginary parts), and exponentiating its Gram matrix entrywise preserves positivity by the Schur product theorem. The remaining real factors are diagonal. Quotient zero norms and let $W(u)|v\rangle=e^{-i\omega(u,v)/2}|u+v\rangle$. This explicit physical Hilbert space is gauge invariant and regular on every finite-dimensional field family. A preferred vacuum or a Hadamard condition is additional state input. The norm example only proves existence. Select a suitable Hadamard state when computing renormalized stress tensors.

## 4. A compact interior graviton pair on any smooth background

This step is what distinguishes gluing from an exterior reconstruction prescription. Work in an arbitrarily small coordinate ball strictly inside the cut. Consider only the twelve gravitational rows of $G$, in canonical coordinates including the usual normalization of off-diagonal momenta. Call this $12\times4$ differential operator $G_g$. Its order is at most two even with a nonzero background scalar. We will find scalar row operators $L,M$ on these twelve variables such that
$$LG_g=MG_g=0,\qquad LJ_g M^*\ne 0.$$
No flatness, analytic regularity, harmonic decomposition or initial-data deformation theorem is needed.

At a point let $A_j$ be the space of order-at-most-$j$ row coefficients annihilating the map on jets from the $(j+2)$-jet of four smearings to the $j$-jet of their twelve gauge variations. For $j=0,\ldots,12$ restrict successively to nonempty open subsets of maximal rank of each smooth finite matrix. On the resulting patch all these spaces are smooth bundles. Their elements extend locally to smooth rows annihilating $G_g$ identically because no derivative hits the row coefficients in this composition. With $A_{-1}=0$, order-$j$ homogeneous symbols of $A_j$ have dimension $\dim A_j-\dim A_{j-1}$. At $j=12$,
$$
 \dim A_{12}\ge 12\binom{15}3-4\binom{17}3=2740
 >6\binom{15}3=2730 .
$$
Hence for some $j$ the symbol space has dimension greater than $6\binom{j+2}2$. If at each covector its evaluation had dimension at most six, evaluation on $\binom{j+2}2$ unisolvent directions would contradict this bound. Such directions are $(a,b,1)$ with nonnegative integers $a+b\le j$, by triangular interpolation in falling factorials. At one direction the evaluation space therefore has dimension at least seven. It cannot be isotropic in the twelve-dimensional canonical symplectic space. Lift two rows with nonzero pairing to smooth sections. Their bracket operator above has nonzero principal symbol of order $2j$, including the adjoint sign.

Extend $L,M$ by zero columns on the matter variables. For compact smooth real test functions $f,g$ in this smaller ball the two variations
$$u=JL^*f,\qquad v=JM^*g$$
satisfy $Pu=Pv=0$ by formal adjunction of $LG=MG=0$. They have zero matter variations, no boundary jets, and $\omega(u,v)=\int f LJM^*g$. Choose $g$ with nonzero image under that operator and $f$ equal to its image. This proves a strictly positive pairing and excludes gauge or radical status. Rescale to one and repeat on disjoint balls for arbitrarily many pairs.

Thus states $|0\rangle$ and $|tu\rangle$ agree on every physical exterior Weyl generator with representative supported on the exterior and on the matched cut charges. More generally they agree on the observables commuting with $W(tu)$, including linear measurements depending only on exterior or cut data. The expectation of $W(v)$ changes by a nonconstant phase. There is no appeal here to a density matrix for a sharp continuum region. Even an ambient regular representation admits such a distinction by taking sufficiently small multiples of $v$ in an arbitrary normal vector state. The symplectic plane splits off by the explicit projection $w\mapsto\omega(w,v)u-\omega(w,u)v$, so genuine interior quantum degrees of freedom survive at fixed exterior data.

This answers the independence question with a qualification. Arbitrary prescriptions for data right up to the cut do have to match (1), much more than a list of total charges. Inside a fixed collar there can be many independent compact changes deeper in the interior. Neither the full exterior restriction on that slice nor its soft charges determine the interior. Observables dressed through the interior and entire spacetime histories are different questions.

## 5. Leading semiclassical extension

Fix the renormalization prescription and a state with a smooth conserved renormalized stress expectation. In the first backreaction equation include the background matter response on the left and the prescribed order-$\hbar$ source on the right. Projecting this equation on the slice gives $Pz=s$ with the normal projections of the source (and the corresponding normalization of the constraint densities). Include local counterterm sources consistently. Require admissible falloff and compatibility with any adjoint zero modes, including surface contributions. Conservation is necessary for propagation by the linearized Bianchi identity.

For each compatible source admitting a smooth global particular solution, subtract its restrictions on the two sides. This gives exactly the preceding homogeneous construction with the same symplectic form. Equivalently match the full affine data and use $\omega_R(Gf,z)-\int_R f\cdot s$ for the boundary expression. Different global choices shift the origin by a homogeneous solution, represented by a Weyl displacement in the chosen sector. This formulation does not infer existence for inconsistent sources. It treats the first mean-metric response, without quantizing interacting gravity.

A concrete degeneracy survives even at this order. Add a free zero-background real spectator scalar, and choose a centred Hadamard quasifree state and two coherent shifts by opposite smooth solutions with compact interior Cauchy data. Their exterior restrictions at the slice coincide. Point splitting of the quadratic stress tensor adds the classical stress of the shift, identical for the two signs everywhere. Thus whenever the common first response is solved it can be taken identical, including the gravitational dressing at infinity. Interior field expectations distinguish the signs. This is consistent with the fact that arbitrary graviton displacements may carry energy at second order and that nonlinear charged observables require dressing.
