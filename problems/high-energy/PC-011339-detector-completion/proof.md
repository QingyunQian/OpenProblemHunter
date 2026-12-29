# What higher calorimeters can add to exact collider data

Qingyun Qian

## Answer and the level of comparison

I obtain a redundancy theorem, the last alternative of [PC-011339](https://openrsi.foundation/openrsi-physics/commons/p/PC-011339/). The qualifier **complete** is essential. Use the one-detector bound on every finite source superposition (the interference form of conformal collider positivity). Use ordinary state completeness in the source-detector channel and just **separated-angle** exchange crossing of two detectors, also between arbitrary sources. Then the projection onto any set of exact CFT data is unchanged by imposing the full hierarchy of energy positivity and detector exchanges. Even contact terms in exchange cannot give extra conditions. This also answers the AdS part for exact holographic data.

The analogous conclusion for a *fixed* external stress tensor with no other sources available would be wrong as a statement about the detector constraints. Below I give a quantitative OPE inequality for this distinction and a truncation certificate. No claim that the original diagonal bounds on the few structures in \(TTT\) solve the CFT bootstrap is involved.

## Lower-level input in OPE variables

Use a fixed nonzero total energy, normalize by it, and write \(K=S^{d-2}\). As usual one can use the momentum direct integral and work almost everywhere, testing on wave packets. The calorimeter commutes with translations, so the construction acts fiberwise. In particular none of the following uses a normalizable plane wave in the full space. Use a complete orthonormal source basis after quotienting null vectors. In the CFT vacuum sector, operator-state correspondence gives this completeness by including **all** local conformal multiplets. Equivalently decompose into positive-energy conformal representations and take their momentum fibers. Translations of a primary give the momentum wave functions, with derivatives multiplying by momentum. Include every non-null polarization, multiplicity and any continuous resolution of the identity. One may work with normalizable packet basis elements throughout, normalizing the flux by total energy on energy bands away from zero. For a given state it suffices to use a closed sector containing it and invariant under the detectors.

The data entering the tests are
\[
 a_{ij}(f) = \frac1{q^0}\int_K f(n)
 \langle i,q|\mathcal E(n)|j,q\rangle\,dn .
\]
The common momentum delta function is stripped. Each is a linear combination of three-point coefficients \(C_{i^\dagger T j}^{(r)}\) with the known two-point normalization and kinematic kernel. Equivalently define the kernel by applying the displayed energy integral to each Lorentzian unit tensor structure and Fourier transforming the external legs. This definition also covers degeneracies and vanishing transforms. There are no higher-point inputs to these numbers. Here are the tests.

1. Require linearity, Hermiticity for real \(f\), the energy sum rule \(a(1)=I\), and \(c^* a(f)c\ge0\) for every nonnegative smooth \(f\) and every finitely supported \(c\). Retain the momentum sum rule when imposed, e.g. \(a(n^j)=0\) in the rest frame.
2. For smooth \(f,g\) with separated supports require
\[
 \sum_k a_{ik}(f)a_{kj}(g)=\sum_k a_{ik}(g)a_{kj}(f). \tag{1}
\]
This is the two-calorimeter exchange equation written by inserting ordinary states. All matrix elements can equally be tested by polarization of diagonal source experiments.

The matrix form in test 1 is the one-point interference bound of [Córdova, Maldacena and Turiaci, §3](https://arxiv.org/pdf/1710.03199), with arbitrary finite source lists. For a derivation of the source-detector state insertion see [Energy Correlator Conformal Blocks and Positivity, §2](https://arxiv.org/pdf/2512.09986). These tests involve arbitrarily many **sources**, never more than two **detectors**.

As in the question, correlators are moments of actual energy observables, i.e. ordinary sequential operator products after angular smearing. Completeness in this channel is a Hilbert-space identity. We do not extend the claim to prescriptions in which renormalized products have independent additive contact counterterms, or to unrelated tensors of moments with no source-channel factorization.

## Proof

For real smooth \(f\), test 1 and the sum rule bound the quadratic form in absolute value by \(\|f\|_\infty\|c\|^2\). Thus it defines a unique bounded self-adjoint operator \(A(f)\) of norm at most \(\|f\|_\infty\), also extending uniformly to continuous \(f\). This follows already by compressing to the finite union of the source supports of two test vectors. Hence each sum in (1) converges absolutely by Cauchy-Schwarz. Equation (1) says these operators commute at separated supports, also for continuous functions by smooth approximation within separated neighborhoods.

Here is the step that removes the diagonal. Take \(0\le f,g\le1\) continuous. On the range interval of \(f\) use the piecewise linear nodal functions with uniform mesh \(h=1/m\), restricted to \([0,1]\), and pull them back by \(f\) to \(p_i\). Thus \(\sum p_i=1,\ f=\sum ih p_i\). Put \(B_i=A(p_i),D_j=A(p_jg)\). Then
\[
 [A(f),A(g)]=\sum_{i,j}(i-j)h[B_i,D_j].
\]
The subtracted term vanishes since \(\sum B_i=I\). Only shifts \(i-j=\pm1,\pm2\) can contribute. For each fixed shift \(r\) the sum \(\sum_j B_{j+r}D_j\) has norm at most one, by testing between unit vectors and applying Cauchy-Schwarz to the two vector lists. Indeed \(\sum B_i^2\le\sum B_i=I\) and \(\sum D_j^2\le\sum D_j\le I\). The same holds in reverse order. The commutator is bounded by \(12h\), hence zero. Linearity handles arbitrary real smearings.

Consider the abelian unital operator algebra generated by the \(A(f)\), closed in norm and under adjoints. On its compact character space \(X\), every \(x\) defines a positive normalized functional \(f\mapsto x(A(f))\), hence by Riesz a probability measure \(e_x\) on \(K\). Momentum sum rules pass pointwise to \(e_x\). The map \(x\mapsto e_x\) is weakly continuous. For any normalized source \(v\), its vector functional gives a probability \(\rho_v\) on \(X\) by the commutative spectral theorem. Consequently
\[
 \langle v|A(f_1)\cdots A(f_N)|v\rangle
   =\int_X\prod_i\left(\int_K f_i\,de_x\right)d\rho_v(x). \tag{2}
\]
This proves all positive-event tests at once, including matrix-valued tests for spinning sources by applying the same representation to the positive matrix measure obtained by polarizing the vector functional on any finite list. It implies the distributional result with all diagonals, since tensor products of continuous functions determine finite measures on \(K^N\). No particles or finite multiplicity are required.

The left side is forced by the lower data. Insert the finite-rank projection \(P\) onto a growing source list between each pair of bounded smeared operators. These expressions are finite OPE sums and converge as \(P\to I\) strongly, by induction using uniform boundedness. The product is therefore unique without assuming absolute convergence of a simultaneous many-index block sum. All permutations follow by adjacent exchanges. More generally any legitimate regrouping that resolves intermediate states computes this same matrix element. Ordinary crossing between *local* CFT channels is retained throughout on both sides of the comparison. It is not deduced from (1). In particular, computing a detector observable via an analytically continued light-ray channel instead must represent the same product for exact data. The theorem does not equate (1) with the local crossing axioms for arbitrary proposed structure constants.

We have shown sufficiency using only the two tests and the kinematical identities. Necessity is immediate by restriction to one and two. Thus, on the same background of ordinary CFT consistency and source-channel factorization, the two feasible sets of full data coincide and so do all their projections.

## Quantitative form for stress-tensor data

Let \(t\) be a unit stress-tensor source, \(A=A(f)\), \(0\le f\le1\), \(\mu_j=\langle t|A^j|t\rangle\). For a finite source list \(P\) containing \(t\) define
\[
 B=PAP|_{P\mathcal H},\qquad b=PA^2t,\qquad c=PAt-b .
\]
Then with Moore-Penrose inverses on the compressed space,
\[
 b^\dagger B^+ b \ \le\
 \underbrace{\lim_{R\uparrow I}\sum_{i,j\in R}a_{ti}(f)a_{ij}(f)a_{jt}(f)}_{\mu_3}
 \ \le\ \mu_2-c^\dagger(I_P-B)^+c . \tag{3}
\]
Here \(R\) denotes finite basis lists. The two endpoints involve only one- and two-detector data. In OPE language the middle tests \(TTi,\ iTj,\ jTT\) including all tensor structures and dimension-dependent kernels, i.e. a five-stress-tensor observable. To prove it, minimize \(\langle At-u,A(At-u)\rangle\) and \(\langle At-u,(I-A)(At-u)\rangle\) separately over \(u\in P\mathcal H\). Their respective linear terms involve \(b,c\), necessarily orthogonal to the corresponding kernels by nonnegativity. Both gaps decrease to zero since \(u=PAt\) is a common trial vector with squared error \(\mu_2-\|PAt\|^2\). In fact the **sum** of the gaps is bounded by this last error, by adding the two trial costs. This proves collapse of the interval and gives a finite-list certificate.

For \(P=|t\rangle\langle t|\) one gets \(\mu_2^2/\mu_1\le\mu_3\le\mu_2-(\mu_1-\mu_2)^2/(1-\mu_1)\), with deterministic endpoint limits. The two scalar bounds are optimal using only the first two moments of a random variable in \([0,1]\). Put its mass at \(0,\mu_2/\mu_1\) for the lower bound and use the reflected construction for the upper. Other angular constraints can of course narrow them.

To see the issue with comparing just the external-\(T\) measurements, on the rest circle take a uniform event plus an antipodal pair in a uniformly random orientation \(\theta\), with respective energy fractions \(1-x,x\). Give the four values \(x=0,1/3,2/3,1\) signed weights
\[
 (1/4,1/4,1/4,1/4)+s(-1,3,-3,1).
\]
These formal moments have permutation symmetry, energy and momentum conservation and rotational covariance, including with a polarization identity matrix. All one- and two-detector distributions are identical to those at \(s=0\), since they are at most quadratic in \(x\). Yet for \(f(\theta)=1/2+(\cos 2\theta+\cos 4\theta)/4\) the cubic moment varies with slope \((2/9)(3/256)=1/384\), unbounded in either direction. Thus (3) at rank one is genuinely additional to the tests on just these reduced measurements. The signed examples are witnesses about projections of detector tests alone. They are not CFTs. The missing mixed-source tests are precisely what makes the full-data answer different.

For any higher ordered product of contractions applied successively to \(v\in P\mathcal H\), write \(u_0=v,\ u_i=PA(f_i)u_{i-1}\). Its error in norm after \(N\) steps is bounded by
\[
 \sum_{i=1}^N
 \sqrt{\langle u_{i-1},A(f_i)^2u_{i-1}\rangle-\|u_i\|^2}.
\]
Indeed propagate the preceding error through a contraction and add the discarded orthogonal tail. For fixed \(N\) every term vanishes under exhaustion. This uses exact two-detector norms or certified upper bounds on them.

## Gravity and scope

For AdS higher-derivative couplings take the relation between exact completions and their boundary data, allowing many completions per coefficient list. Intersect it with the two feasible sets proved equal above, then project onto the coefficients. The projections are equal, independently of the holographic dictionary used. This gives a negative answer for *additional independent* constraints in AdS. The operator argument also works directly wherever a gravitational theory has the stated normalized flux observables on a complete physical source sector with the two tests. It makes no assertion that a gravitating theory lacking these observables has an ordinary local CFT calorimeter. Finite-order effective actions, finite lists of external states and finite derivative expansions may still benefit substantially from higher correlators. They do not implement all the lower tests.

[Belin et al.](https://arxiv.org/pdf/2608.26246) and [Ricci, Riembau and Son](https://arxiv.org/pdf/2611.31587) treat event measures and positive detector observables. See also the discussion of multi-detector bootstrap constraints in [Multi-detector event shapes from CFT correlators](https://arxiv.org/pdf/2612.15730). The point here is the converse reduction to exact source matrices, including the separated-angle hypothesis, uniqueness of the hierarchy and a quantitative compressed OPE test.
