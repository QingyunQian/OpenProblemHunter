# PC-5812 · Conditional Gram increments for projected reheating weights

**Partial result.** The record vectors, overlaps and amplitudes for the open bubble and collision surfaces are unknown here. Identification, finiteness and the physical weight ratio remain undetermined.

Hassfeld et al. motivate the alternatives. I restrict the result to the abstract projector model, with an incremental formula for singular and nearly dependent records.

## Conditional analysis

This abstract model takes a local Wheeler–DeWitt (WDW) projector rule and the cosmological central dogma (CCD) as motivation. The examples are toy models with freely specified records. Equality of physical observations, finiteness of the joint record space and finiteness of the projected WDW norm are separate properties. I give tests for all three. A finite record space with exact hyperbolic symmetry forces orbitwise identification. Conversely, if increasingly distant records decorrelate while their amplitudes stay uniformly nonzero, the relative weight diverges.

Use a physical positive inner product, as needed for the projector rule of Hassfeld et al. Take a de Sitter comparison event with weight $0<w_B<\infty$. A finite patch ensures finiteness for finite state components there but need not give a nonzero denominator. For a Hilbert vector $\Psi$, every orthogonal projection already has weight at most $\|\Psi\|^2$. The interesting case in the source is a locally defined, nonnormalizable WDW solution.

## What must be projected

For outcome $A$ let $Q_x$ denote its physical record projector in portion $x$. Include all environment and observer labels required by the outcome definition. Pass to the physical space before comparing records. Equality of all expectation values for two projectors implies $Q_x=Q_y$ by polarization. On a preparation space with isometry $V$ the corresponding operational test is equality of $V^\dagger Q_x V$ and $V^\dagger Q_y V$. These compressed effects can coincide while the full projectors differ. To identify entire local degrees of freedom one needs the same correspondence for the full algebras, including joint experiments.

For the event that there is an $A$ record, without specifying its location, the smallest subspace containing all local alternatives defines
$$
 \mathcal R_A=\overline{\sum_x{\rm ran}\, Q_x},\qquad P_A=\bigvee_x Q_x .
$$
For commuting records the finite-set version is $1-\prod_{x\in F}(1-Q_x)$. For incompatible records the join means a span test, with no simultaneous assignment of outcomes. Mutually exclusive records specifying which observer was selected can instead occupy orthogonal labelled sectors. Summing overlapping local projectors generally fails idempotence. Weighting by observer multiplicity requires a sampling prescription or a further index register. Volume times observer density alone does not evaluate a WDW projector.

## Necessary and sufficient criterion

Choose normalized physical record vectors $u_j$ spanning the intended test domain densely in $\mathcal R_A$, with well-defined amplitudes $b_j=\langle u_j|\Psi\rangle$. Include all domain vectors that must be tested, or require extension by continuity. For a finite list $F$, write $U_F$ for its column map, $G_F=U_F^\dagger U_F$ and $+$ for Moore–Penrose inversion. Consistency with all linear relations requires $b_F\in{\rm ran}\,G_F$. The projector and weight are
$$
 P_F=U_FG_F^+U_F^\dagger,\qquad
 w_F=b_F^\dagger G_F^+ b_F .
$$
The first identity follows by singular value decomposition. The second follows since $U_FG_F^+ b_F$ is the unique vector in the span with the prescribed overlaps. Equivalently,
$$
 w_F=\sup_{c:\ c^\dagger G_F c>0}
 \frac{|c^\dagger b_F|^2}{c^\dagger G_F c}.
$$
The joint space is finite dimensional exactly for uniformly bounded ranks of $G_F$, with dimension their maximum. More importantly,
$$
 \boxed{\quad w_A/w_B=\frac{1}{w_B}\sup_F b_F^\dagger G_F^+b_F.\quad}
$$
A finite value is equivalent to boundedness of the WDW functional on the record span. It then has a unique Riesz representative in the completion. If the supremum diverges, no finite representative exists. This uses all finite subsets, independently of an exhaustion order.

As an example take one record per cell with $b_j=m\ne0$ and $G_{ij}=(1-\rho)\delta_{ij}+\rho$, $0\le\rho\le1$. Then $w_N=|m|^2 N/[1+(N-1)\rho]$. Realize $u_j=\sqrt\rho\,e_0+\sqrt{1-\rho}\,e_j$ in an orthonormal basis. At $\rho=1$ there is one record. At $0<\rho<1$ the record dimension is infinite and the weight is finite with representative $m e_0/\sqrt\rho$. At zero overlap, uniform amplitudes give divergence. Orthogonal records with $b_j=2^{-j/2}$, $j\ge1$, instead give finite unit weight.

More generally if $\lambda_{\max}(G_F)\le C$ and $|b_j|\ge b_*>0$ on arbitrarily many records, $w_F\ge |F|b_*^2/C$. On an unbounded visible portion with overlaps tending to zero at large separations, choose $N$ cells so far apart that every off-diagonal magnitude is at most $1/N$. The row-sum bound gives $C\le2$. Thus even approximate separation suffices for divergence with a uniform lower amplitude.

## Symmetry sharpens the alternatives

An ideal open FRW reheating slice has geometry $H^3$ with connected isometry group $SO_0(3,1)$. In an ideal two-bubble collision with residual $SO_0(2,1)$ symmetry the argument applies on each unbounded homogeneous $H^2$ orbit. Perturbed collisions can break that symmetry. The projector criterion still holds for the actual exposed sets.

Suppose the physical record space is finite dimensional and the group acts continuously and unitarily with $Q_{gx}=U(g)Q_xU(g)^\dagger$. Every projector on one transitive orbit is identical. To prove this even for a projective unitary action, use conjugation on matrices, an ordinary unitary representation in the Hilbert–Schmidt metric. For distinct boosts $K_i,K_j$ and $J=[K_i,K_j]$ the Lie algebra has $[K_i,J]=K_j$. Thus $K_j\pm J$ are eigenvectors of $\operatorname{ad}K_i$ with eigenvalues $\pm1$. In the unitary representation the image of $K_i$ is skew-Hermitian, so its commutator action has only imaginary eigenvalues. Both real-eigenvalue vectors must map to zero. Varying $i,j$ kills the Lie algebra and the connected group acts trivially by conjugation. In a collision, identification along each orbit does not imply identification between orbits.

In an infinite-dimensional space suppose instead that WDW amplitudes on the record span are invariant under an ordinary unitary action. A finite representative must then be an invariant vector by uniqueness. A matching invariant Hilbert vector also suffices. The regular action on $L^2(H^d,d{\rm vol})$ has no nonzero invariant vector since any such function is constant almost everywhere and the volume is infinite. Constant nonzero amplitude density on this space gives a distributional functional with infinite weight. A shared invariant summand changes that conclusion.

The CCD gives a finite patch. It does not imply covariance on a finite space of all terminal records. If all accessible observations act within one finite preparation space with exact covariant action, the same conjugation argument identifies the compressed effects along each orbit. Merely evolving a finite set of initial vectors into an infinite space does not ensure measurements preserve their span. For instance, a one-dimensional incoming space can map isometrically to $\sum_{j\ge1}2^{-j/2}e_j$. Orthogonal location measurements then give infinitely many distinct conditional states.

## Even finite incoming current is insufficient

Consider a sourced constraint with a finite de Sitter sector containing a comparison vector of amplitude one, and an outgoing terminal sector $\bigoplus_{j\ge1} L^2(\mathbb R,du)$. Label distinct cells by $j$. Use the identity operator on the de Sitter sector with that comparison vector as its source. Use the self-adjoint translation generators $-iv_j\partial_u$, $v_j>0$, in the terminal channels. Let $f$ be a smooth step from zero to one in $0<u<1$. Outgoing solutions $\Psi_j=a_j f(u)$ have source $-iv_j a_j f'(u)$, zero incoming amplitude and outgoing current $v_j|a_j|^2$. Project onto records at $1<u<2$, where the state is constant. Equivalently use one normalized constant packet per channel in this interval. Then
$$
 J_{\rm out}=\sum_j v_j|a_j|^2,\qquad
 w_A=\sum_j |a_j|^2 .
$$
Take $v_j|a_j|^2=2^{-j}$. For $v_j=1$ the weight is one. For $v_j=2^{-j}$ it is infinite. Both sources are square integrable because $\sum v_j^2|a_j|^2\le1$, and both currents are one with identical channel allocation. A lower bound on velocities, equivalently an upper bound on residence times here, restores finiteness. This tests nonuniqueness in the sourced projector prescription without imposing hyperbolic covariance on the channel speeds. The translation generators illustrate the logical alternatives and do not purport to specify the gravitational Hamiltonian.

The examples give no Minkowski-to-de-Sitter number for either physical surface. A finite effective reheating algebra with finite amplitudes, a physical overlap kernel with a bounded restricted state, or sufficient dynamical control of residence can each give finiteness. An infinite exposed subset with nondecaying amplitudes and decorrelating records gives divergence, including for an exposed collision surface. Selecting among these alternatives requires the physical record algebra and the WDW solution on it.

## A sequential diagnostic conditional on the missing inputs

The missing information can be separated record by record. For an existing list write $G,b$ for its Gram matrix and amplitudes, $g=U^\dagger u$ for the new overlaps and $\beta$ for the new amplitude. Set $s=1-g^\dagger G^+g$. The new weight minus the old weight equals
$$
 \Delta w=\frac{|\beta-g^\dagger G^+ b|^2}{s}\qquad(s>0).
$$
Indeed $u-UG^+g$ is orthogonal to the old space and has squared norm $s$. For $s=0$ the numerator must vanish by consistency and the increment is zero. For a countable dense enumeration the sum of increments divided by $w_B$ gives the ratio, possibly infinite, by monotone exhaustion of the finite-span supremum. In particular nearly parallel records need not have a negligible effect. For residual norm $2^{-j}$ a residual amplitude $2^{-j}$ adds unit weight at every step, whereas $4^{-j}$ contributes a summable $4^{-j}$. The actual $s$ and residual amplitudes must come from the constraint and physical inner product, including for collision reheating.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005812/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14143#issuecomment-8209742611) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/6cbf68a416c9c9983575ee6265e7c8985c411797/problems/cosmology/PC-005812-observer-projection) · [Sources and checks](README.md)
