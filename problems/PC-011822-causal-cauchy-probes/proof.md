# Weak causality implies past-support non-increase via local Cauchy-data swaps

Qingyun Qian and Huai-Ming Yu

We use the compact-smearing generated algebras of the question. We use free fields with their usual unconstrained Cauchy data (complex Klein–Gordon and CAR, including the self-dual description). For the scalar part use only the inherited cones defined below. For CAR the maps below are also norm-continuous UCP maps. We assume the stated Haag property, including for regions with several components.

## Which matrix order?

**Unconditional scope.** The answer claimed here concerns the parity-even CAR net under the hypotheses of the question. The finite CAR subalgebras carry the usual matrix order, also on their even parts. A finite set of generators lies in a finite-mode algebra stable under parity. A positive invariant matrix in that algebra has its positive square root there and the square root is again invariant by uniqueness. Thus the inherited matrix order there agrees with the intrinsic sums-of-squares order. Embedding into the two-copy CAR algebra and slicing by the even auxiliary state preserves this order at every matrix size. These are contractive maps in the CAR norm and extend by continuity.

**Conditional scalar statement.** Write $\mathcal F$ for the full polynomial CCR field algebra and $\mathcal A=\mathcal F^{U(1)}$. For each $k$, take
$$
 C_k=M_k(\mathcal A)\cap\{\textstyle\sum_l X_l^*X_l:X_l\in M_{s_l,k}(\mathcal F)\}.
$$
Use the same prescription on every local algebra. This is the order for an observable realized inside the field algebra, allowing charged factors in a square whose result is neutral. It is positive in restrictions of field states. It is an additional choice. With this order the substitution into two copies is a star homomorphism. For any rectangular factor after substitution, write $X=\sum_i A_i\otimes b_i$. The slice of $X^*X$ is $\sum_{ij}\sigma(b_i^*b_j) A_i^* A_j$, a sum of matrix squares in the first field algebra by factoring the finite positive Gram matrix. Diagonal gauge covariance and the invariant state make the sliced sum neutral. This proves complete positivity on $C_k$ for every $k$. The argument does not factor the result into neutral squares.

**Why this qualification matters.** The [reviewer's example](https://github.com/OpenRSI-Foundation/physics-commons/issues/4205#issuecomment-7923372412) uses $N=Q_1(f)^2+Q_2(f)^2$, $R=Q_1(cf)^2+Q_2(cf)^2$, with $c=\cos\theta$ and $s=\sin\theta$. Put $a=\sigma(Q'_1(sf)^2)>0$ and $b=\sigma((Q'_1(sf)^2+Q'_2(sf)^2)^2)$. Invariance kills odd moments and makes the covariance scalar. Expanding gives the Schwarz defect $4aR+(b-4a^2)1$. Under the algebraic CCR substitution $Q\mapsto iQ,\ P\mapsto-iP$ the invariant polynomials, of even total degree, carry a star automorphism since the factors of $i$ give real coefficients in every even word. It sends $R$ to $-R$. Composing with field states of arbitrarily large $R$ expectation gives intrinsic states with negative expectation of the defect. Thus the scalar probe cannot be intrinsically UCP. Below, statements involving the scalar are only for the displayed inherited order.

## A localized probe

We detail the free-field input. On a smooth spacelike Cauchy surface $\Sigma$ label fields by compactly supported smooth data. The causal propagator takes a smearing in $D$ to data supported in $J(D)\cap\Sigma$. Conversely data with compact support $L$ give a field localizable in any open neighborhood of $L$. Indeed evolve the data and apply the equation operator to a time cutoff of the solution from zero to one across a sufficiently thin slab. The retarded minus advanced solution recovers the original one, up to the sign convention. Finite propagation and compactness place the source in the neighborhood. These facts hold for the first-order equation as well. The KG symplectic form pairs value with normal derivative pointwise, antisymmetrized and integrated, treating the complex field as a real doublet. The CAR inner product integrates the pointwise Cauchy inner product. We use precisely these free-field facts, see Bär and Ginoux for the hyperbolic framework.

Fix a compact patch $L\subset\Sigma$ and smooth $\theta$ supported there, equal to $\pi/2$ on a smaller open patch $V$. For each datum $f$ substitute
$$
 f\longmapsto (\cos(\theta) f,\ \sin(\theta) f)
$$
in two independent copies, multiplying both scalar data components by the same function. This is a canonical embedding since the pointwise pairings add with coefficient $\cos^2\theta+\sin^2\theta=1$. In the CAR case use the graded product. The embedding commutes with simultaneous gauge rotations or parity. Follow it by taking the state of the second copy in any invariant state (average a regular state over the compact group, or use the CAR trace). Call the resulting map $D_L$. It is unital and CP by compression to the auxiliary cyclic vector. For CAR one can represent the second odd generators with the grading operator on the first factor, or reorder each word with auxiliary variables last before slicing. Odd auxiliary terms vanish. On polynomials the same compression is algebraic, since the auxiliary moments in each finite list of words form a positive Gram matrix. The result is in the invariant algebra. The free polynomial relations are preserved, and the standard nondegenerate CCR polynomial and CAR field algebras have faithful nonzero field representations. We take the physical subalgebra inside the field algebra as specified.

The probe fixes the algebra spacelike to $L$ since such data vanish there on the slice. Its entire range commutes with **all** fields with data supported in $V$. Indeed the surviving first-copy variables vanish on $V$ and in the CAR case occur in even words.

## Strong causality of the probe

Let $H$ be any compact subset of $M\setminus J^+(L)$ and take an observable generated in $H^\perp\cap (M\setminus J^-(L))$. For smearings supported on a compact union $C$ there, every correction to first-copy data is supported in
$$
 L\cap J(C)=L\cap J^-(C)\subset H^\perp .
$$
A point of this intersection cannot precede $H$ by the position of $H$, and cannot follow $H$ since $C$ is spacelike to it. The corrected variables are sums of the original ones and fields localizable in $H^\perp$. Taking the auxiliary expectation leaves an invariant polynomial in that region, including cross terms when it is disconnected. Thus *any* update local to $H$ fixes the result. This proves strong causality. Norm limits give the CAR extension. An extended unitary at arbitrary spacetime points would require a separate support argument.

## Returning to the earlier region

Take a polynomial $B$ supported on a compact union $C\subset R_+$. Let $S$ be a smooth spacelike Cauchy surface of $R_-$ and $T=J(C)\cap S$. Every inextendible causal curve through $C$ meets $S$, since it meets $R_-$ by dependence and its connected portion there is inextendible there by causal convexity. The intersection is unique. The shadow $T$ is compact. To recall the argument, extend segments from $C$ to $S$ in both directions and parametrize by a complete auxiliary Riemannian arclength. A subsequence through convergent starting points tends on compact intervals to an inextendible causal curve by the limit curve theorem in a globally hyperbolic spacetime. It crosses $S$ in the open set $R_-$. Nearby curves cross a relatively compact piece of $S$ there as well, and uniqueness forces their chosen intersection to converge. Also $J(C)\subset J(T)$ by extending any joining causal segment. This use of the two-sided shadow covers points on either side of $S$.

Set $O=T^\perp\cap K_{\rm in}$. It lies in $C^\perp$. It contains a Cauchy surface of $T^\perp$. Indeed each inextendible causal curve there has a nonempty initial portion outside $J^+(K)$. Otherwise its past tail would be trapped in the compact diamond between $K$ and a fixed point of the curve, with a past endpoint on the boundary of $T^\perp$. Such an endpoint must be in $J^-(T)$, since starting in $J^+(T)$ prevents entry into the complement. This contradicts $T\subset K_{\rm in}$. Strong causality rules out endless imprisonment without an endpoint. The initial portion is inextendible in $O$ and intersects its Cauchy surface exactly once. Both open sets are causally convex and globally hyperbolic. Thus $\mathcal A(O)=\mathcal A(T^\perp)$ by time slice. The empty complement case needs no test.

For any point of $O$ choose a smooth global Cauchy slice through it and nested patches $V,L$ as above inside $O$. The data of smearings in a sufficiently small neighborhood of the point lie in $V$ by finite propagation, using compact causal shadows on that slice. Weak causality gives $D_L(\Phi(B))=\Phi(B)$ since $C\subset L^\perp\cap K_{\rm out}$. The range property now yields commutation with each of those smeared fields in the ambient field algebra. A finite partition of unity on each test support gives commutation with all fields smeared in $O$, including products joining different components. Consequently $\Phi(B)$ commutes with $\mathcal A(T^\perp)$, so the assumed Haag property gives $\Phi(B)\in\mathcal A(R_-)$. This proves the desired inclusion, with norm continuity extending the conclusion to the CAR norm closure.

The real-scalar localization strategy is due to Jubb. The two-copy probe supplies the missing physical test for invariant observables. The proof uses neither a charged operation on the physical net nor a hypothesis that neutral local polynomials in tiny connected patches generate every bilocal observable. A different question on full weak closures would require control of the extensions of the probes and updates.

## Sources

- [PC-11822](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11822)
- [Jubb, Causal State Updates in Real Scalar Quantum Field Theory, Sec. III](https://arxiv.org/abs/2106.09027)
- [Bär and Ginoux, Classical and Quantum Fields on Lorentzian Manifolds](https://arxiv.org/abs/1104.1158)
