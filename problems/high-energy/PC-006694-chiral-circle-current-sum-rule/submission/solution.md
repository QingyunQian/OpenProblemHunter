# PC-6694 · A quantized separated-point current sum rule for a principal chiral conformal circle

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Asymptotic safety of the three-dimensional SU(N_f) principal chiral model with topological Skyrme theta_B term](https://openrsi.foundation/openrsi-physics/commons/p/PC-006694/)

**Partial result**

For a smooth critical circle the parity-odd two-current coefficient with the exactly marginal tangent must integrate to one unit for one chiral factor and minus one for the other, in an explicit separated-point normalization. Thus the winding cannot reside in contact terms alone on such a circle. A gapped branch with analytic local current response cannot go around the circle smoothly and return to the same state.

This imposes a conformal-data test on the proposed family. It neither constructs the critical point nor excludes a family obeying the sum rule. It allows singularities or branch changes in the gapped phase. The theorem requires a gauge-invariant local source prescription on the lifted angular parameter, the stated anomaly matching and a smooth critical path with an ordinary marginal tangent.

## Statement and source assumptions

Write $\theta=\theta_B$ on the real cover of its circle. The winding anomaly fixes a period of a *separated-point* coefficient along any smooth critical family with the following properties.

1. Couple the two compact chiral groups to background connections with fixed charge normalization. It suffices to use liftable $SU(N_f)_L\times SU(N_f)_R$ backgrounds on closed three-manifolds. Use a scheme with ordinary background gauge invariance on the real cover, including for smooth local variations of $\theta$. The critical theory carries the PCM parameter anomaly with no additional sector carrying away a portion of it.
2. At criticality there is a smooth local family of unitary three-dimensional CFTs. Its tangent along the tuned path is an ordinary neutral exactly marginal scalar primary $\mathcal O_\theta$ of dimension three in the source functional, possibly a linear combination. The tangent differentiates the entire path, including the variation of the tuned kinetic coefficient. Local source differentiation agrees with insertions at separated points and obeys the usual local contact-term rules. Current normalization is fixed throughout.

Let $b_{L,R}(\theta)$ be the coefficients of the parity-odd tensor structure of $\langle J J\mathcal O_\theta\rangle$ in the normalization constructed below, including the sign of the derivative of $W=\log Z$. With anti-Hermitian connections and the orientation below,

$$\int_0^{2\pi} b_R(\theta)\,d\theta=1,\qquad \int_0^{2\pi} b_L(\theta)\,d\theta=-1.\tag{1}$$

These are constraints on the CFT data of the critical locus, even with a varying kinetic coupling. In particular a family whose separated parity-odd tangent structures vanish everywhere cannot implement the specified circle merely by adjusting contact terms. This conclusion is stronger than the parameter anomaly by itself, which is a statement about background functionals.

## Monodromy and a choice of lift

Use $C(A)=(8\pi^2)^{-1}\int\operatorname{tr}(A\,dA+2A^3/3)$ in the fundamental trace, suppressing wedge products. For $A^U=U^{-1}AU+U^{-1}dU$, the Maurer–Cartan identity gives $C(A^U)=C(A)-Q[U]$ on a closed manifold. With $U\mapsto g_L^{-1}U g_R$ the connections $A_L^U,A_R$ transform under the same right gauge transformation. A gauged winding is therefore

$$Q_A=C(A_R)-C(A_L^U)=Q[U]+C(A_R)-C(A_L).$$

For locally varying $\theta$ a gauge-invariant density for this difference is the transgression $(4\pi^2)^{-1}\int_0^1du\,\operatorname{tr}[(A_R-A_L^U)F_{A_L^U+u(A_R-A_L^U)}]$. Integrating it gives the displayed difference by differentiation of $C$. At zero sources it gives the original winding. Integer winding implies

$$Z(\theta+2\pi,A)=Z(\theta,A)\exp\{2\pi i[C(A_R)-C(A_L)]\}.\tag{2}$$

The opposite sign convention for a Hermitian background Chern–Simons functional reverses the level labels. Retuning the parity-even coupling along a periodic critical path leaves (2) unchanged.

Define $\kappa_X$ by the degree-one parity-odd quadratic response $2\pi i\kappa_X C^{(2)}(A_X)$ in $W$, with $C^{(2)}(A)=(8\pi^2)^{-1}\int\operatorname{tr}(A\,dA)$. This is the allowed odd two-current tensor by rotations, conservation and scaling. Large background gauge transformations allow integer shifts of a local Chern–Simons counterterm. Smooth choices on a connected lift differ in such level by a constant. Equation (2) gives $\kappa_R(2\pi)-\kappa_R(0)=1$ and the opposite difference for $L$. The question is whether these changes require a signal at noncoincident points.

## Normalizing the three-point structure at separated points

Use a test source $f$ for a local change of $\theta$ and restrict the gauge field to one fixed Cartan direction, so that the quadratic functional is Abelian. On the auxiliary Euclidean upper half-space with hyperbolic metric $(dz^2+d\mathbf y^2)/z^2$, let $\widehat f$ be the regular harmonic extension and $\widehat A$ the regular Maxwell extension. For transverse boundary Fourier components their expressions in radial gauge are

$$\widehat f(z,\mathbf k)=(1+kz)e^{-kz}f(\mathbf k),\qquad \widehat A_i(z,\mathbf p)=e^{-pz}A_i(\mathbf p),$$

where $k=|\mathbf k|$, $p=|\mathbf p|$. A boundary gradient is extended as pure gauge. Define the trilinear structure, linear in $f$ and quadratic in $A$, by

$$\mathcal B[f,A]=\frac{2\pi i}{8\pi^2}\int_{z>0}\widehat f\,\operatorname{tr}(d\widehat A\wedge d\widehat A),\tag{3}$$

with bulk orientation inducing the chosen orientation at $z=0$. This is an auxiliary construction of a conformal tensor. It uses no gravitational assumptions about the PCM. The scalar equation is $\widehat f''-2\widehat f'/z-k^2\widehat f=0$ and the Maxwell equation is $\widehat A_i''-p^2\widehat A_i=0$, so the displayed extensions solve invariant equations with the specified sources. The hyperbolic isometries induce boundary conformal transformations. Uniqueness of the regular extensions up to gauge, or their Fourier formulas, gives covariance for the dimension-zero scalar source and the background one-form. Thus (3) gives the conserved odd structure of two dimension-two currents and a dimension-three scalar.

For momenta adding to zero the radial factor multiplying the two field-strength numerators is

$$\int_0^\infty(1+kz)e^{-(p+q+k)z}dz=\frac{p+q+2k}{(p+q+k)^2}.$$

One field strength carries a radial derivative and one a spatial curl. With nonparallel momenta and suitable transverse polarizations the result is nonzero. Most importantly, Stokes' theorem for $f=1$ gives exactly

$$\mathcal B[1,A]=2\pi i C^{(2)}(A).\tag{4}$$

One may take the limit of a soft scalar source at fixed nonzero opposite current momenta. The Fourier formula shows continuity there. It is essential to keep the scalar momentum independent while fixing the contact terms.

To see uniqueness at separated points, place the scalar at infinity and the two currents at zero and on a fixed axis by a conformal transformation. The stabilizer rotates the transverse plane. The only orientation-odd invariant bilinear of two vector polarizations is their transverse antisymmetric contraction. Scaling fixes the distance dependence. There is thus at most one odd structure. The following contact analysis and (4) also show that (3) cannot vanish away from coincidences. Define $b_X$ by matching the separated odd part of the $f A_X^2$ term of $W$ to $b_X\mathcal B$. Using the same quadratic functional on both sides avoids a factor of two from the identical currents.

## Why a new contact coefficient cannot change the soft limit

For constant $f$ the term $f C^{(2)}(A)$ alone looks like an independent contact. For variable $f$ both current Ward identities apply at independent momenta $\mathbf p,\mathbf q$. The scalar is neutral and the Cartan currents commute. A purely local odd ambiguity of the required scaling is a polynomial of degree one, necessarily

$$\epsilon_{ij\ell}(u p_\ell+v q_\ell).$$

Contracting first with $p_i$ and then with $q_j$ forces $v=u=0$. Higher-derivative local terms, if retained with cutoff coefficients, cannot affect the degree-one response.

There is also no odd ambiguity on a partial diagonal. Here are the dimension and spin checks using locality of source contact terms. A delta function with $n$ derivatives in a collision of the marginal insertion and a current leaves an operator of dimension $3+2-3-n=2-n$ to pair at a separate point with the remaining current. Only the current conformal family can have a nonzero such two-point function. In a unitary theory a primary current is orthogonal to descendants of other families. Thus $n=0$ and the paired operator is a dimension-two current. The rotationally invariant map between the two vector indices is proportional to the identity. Its separated two-current function has even tensor structure. Any odd two-current contact would put all three points together, already treated above. In a collision of the two currents the remaining dimension would be $2+2-3-n=1-n$, which cannot pair at separated points with a dimension-three primary. Derivatives on a fused operator are included in the dimension count. Here odd refers to the tensor structure at fixed parameter, independently of intrinsic labels under a discrete symmetry.

Consequently (3) is nonzero at separated points, since otherwise (4) would contradict the contact classification. The same classification proves that the conserved odd extension of the measured separated structure is unique at this order. Applying (4) to the local derivative of $W$ now gives

$$\partial_\theta\kappa_X=b_X(\theta).$$

Integrating proves (1). This derivation does not discard contact terms in a zero-momentum insertion. It fixes them by the nonzero-momentum Ward identities before taking the limit.

## Consequences and limits

In any coordinate on the critical path $b_X d\theta$ is a one-form. If $ds$ is the positive line element from the two-point norm of the tangent and $\widehat b_X$ the same coefficient for a unit tangent, then $1\le\int |\widehat b_X|\,ds$. In particular a uniform bound $B$ on the absolute unit-tangent coefficient enforces a length of at least $1/B$. Directly in the microscopic angular coordinate, some point has $|b_X|\ge1/(2\pi)$ for each chiral factor. The theorem does not require the two points to coincide.

On a symmetric gapped side with a smooth single branch, suppose the local three-source response is analytic near zero momenta, as for exponentially clustering local correlations including their smooth variations. The two current Ward identities annihilate its degree-one odd Taylor polynomial by the same independent-momentum argument. Therefore the low-momentum Chern–Simons coefficient is locally constant. Such a branch cannot remain smooth, gapped and return to the same response branch over the full lifted period with (2). Branch changes, a failure of analyticity or extra sectors evade this argument. This is consistent with the known anomaly obstruction in the source problem.

Equation (1) gives information on the critical theory itself, whereas the branch argument concerns its proposed deformation. Neither determines whether microscopic dynamics produces a critical locus, a singular family or first-order behavior.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006694/)

- [PC-6694](https://openrsi.foundation/openrsi-physics/commons/p/PC-006694/) and [Does hot QCD have a conformal manifold in the chiral limit?](https://arxiv.org/abs/2603.09977), especially equations (7)–(9) for the parameter anomaly and the discussion of the possible critical family. The monodromy itself is prior input.
- [Closset et al., Comments on Chern-Simons Contact Terms in Three Dimensions](https://arxiv.org/abs/1206.5218v2) for the quantization and physical content of current contact terms.
- [Jain et al., Higher spin 3-point functions in 3d CFT using spinor-helicity variables](https://arxiv.org/abs/2106.00016) for conserved parity-odd three-point structures with a scalar. The normalization below is fixed by a boundary term and does not require a holographic dual.
