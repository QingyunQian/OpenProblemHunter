# A trace condition and a symmetry theorem for PEPS belief propagation

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

Partial result on [PC-90200](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90200), posed by [Xinglang Zhang and Zhiqing Cui, #2079](https://github.com/OpenRSI-Foundation/physics-commons/issues/2079). We use their fixed basis, positive definite Gram matrices, transposes and trace normalizations. The maximum degree is four. All dimensions are finite. The unrestricted uniqueness assertion below five remains open.

## 1. Results

At a vertex $v$ let $G_v$ act on its incident legs. On output leg $i$ write $B_{v,i}$ for contraction with the incoming messages on the other legs, before transpose. Thus
$$
 \langle z,B_{v,i} z\rangle=\operatorname{Tr}\left[G_v
  \left(|z\rangle\langle z|_i\otimes\bigotimes_{j\ne i}A_j\right)\right].
$$
The simultaneous BP step $F$ sends $B_{v,i}^{\mathsf T}/\operatorname{Tr} B_{v,i}$ across the edge to its neighbor. Write $\kappa(H)$ for the extreme eigenvalue ratio of a positive definite matrix. Define
$$
 t(K)=\frac{3(K-1)}{2(K+1)},\qquad
 \kappa_v=\kappa(G_v),\qquad \ell_{v,i}=\kappa(\operatorname{Tr}_i G_v).
$$
Here $\operatorname{Tr}_i$ removes just the output leg. A scalar has condition number one. Assume $\kappa_v\le5$ throughout.

**Theorem A (partial traces).** If
$$
 L=\max_{v,i}\{t(\kappa_v)+t(\ell_{v,i})\}\le1,                        \tag{1}
$$
then there is exactly one normalized fixed point. Synchronous iteration converges from every trace-one PSD initialization, geometrically if $L<1$ and at least as fast as $O(s^{-1/2})$ after $s$ steps when $L=1$. This includes condition number **five** if each trace over one leg is scalar. The theorem also covers open neighborhoods of entangled examples arbitrarily close to five.

**Theorem B (symmetries).** A compatible unitary symmetry consists of unitaries $U_{v,e}$ on the incidences such that the two ends on every edge are complex conjugates in the paired bases and
$$
 \left[G_v,\bigotimes_{e\ni v}U_{v,e}\right]=0
$$
at every vertex. At $\max_v\kappa_v\le5$, every fixed-point message commutes with every such symmetry at its receiving leg. Along any synchronous orbit the difference from the symmetry-transformed orbit tends to zero at the rates in Theorem A with $L$ replaced by $\max_v t(\kappa_v)$. No partial-trace assumption is needed here. In particular:

1. If the only operators commuting with all the available unitaries on each leg are scalars, the unique assignment is the maximally mixed one and every orbit converges to it, including at five.
2. If these commutants are abelian on all legs and $\max_v\kappa_v<5$, the assignment is unique. This includes simultaneous diagonal phase symmetries with simple spectrum on each leg, for instance arbitrary qubit parity-preserving local Gram matrices in compatible bases. This second conclusion uses the proposers' classical diagonal theorem.

The bound five against symmetry breaking is sharp by the proposers' constant-string example. The same argument also proves that any two fixed points with identical lists of unnormalized output traces must agree, even without any symmetry or (1).

## 2. Balanced comparison of two sets of messages

For nonzero PSD matrices define $d(A,A')$ as the least $r\in[0,1]$ with
$$
 -r(A+A')\preceq A-A'\preceq r(A+A').
$$
Equivalently take the supremum of the absolute difference divided by the sum of the two quadratic forms, ignoring zero denominators. This is invariant under transposition. We need only this comparison, without any triangle inequality. For a list of messages use the maximum $d$.

Take two lists of trace-one inputs at distance at most $r>0$. For each leg set
$$
 H_\pm=(A+A')/2\ \pm\ (A-A')/(2r),\qquad
 p=(1+r)/2,\qquad q=(1-r)/2 .
$$
Both endpoints are PSD **and trace one**. Then $A=pH_++qH_-$ and $A'=qH_++pH_-$. Each output has at most three input legs, so after padding with unused signs a scalar contraction of a matrix of condition number $K$ compares expectations of a table $w$ on three signs. Scale the matrix to have spectrum in $[1,K]$. Evaluate it on products of the endpoints, with a fixed unit test vector on the output leg if needed. Every table entry then lies in $[1,K]$. The two sign laws have independent plus probabilities $p$ and $q$ respectively. No simultaneous diagonalization of matrix inputs is used.

**Scalar bound.** Let $P,Q$ denote these laws and $c=K-1\in[0,4]$. Then
$$
 \frac{|\mathbb E_P w-\mathbb E_Q w|}{\mathbb E_P w+\mathbb E_Q w}
 \le t(K) r(1-r^2/3).                                               \tag{2}
$$
For $c=0$ this is immediate. It suffices to maximize the signed ratio by reflecting all signs. At an optimum with ratio $a\ge0$, maximize the linear expression with coefficients $P(x)-Q(x)-a(P(x)+Q(x))$. Assign the high weight to positive coefficients and the low weight to the others. For $0<r<1$ the likelihood ratio grows with the number of plus signs. Only two or three plus signs can have positive coefficients, and a tie can be given either weight. The all-low table gives zero. Thus it suffices to test the all-plus event and the strict majority event. Their ratios are respectively
$$
 \frac{cr(3+r^2)}{8+c(1+3r^2)},\qquad
 \frac{cr(3-r^2)}{2(2+c)}.
$$
The latter is the right side of (2). With $x=r^2$, the difference after removing $cr$ and clearing the two denominators has numerator
$$
 (3-x)(8+c+3cx)-2(2+c)(3+x)=3(1-x)[4-c(1-x)]\ge0.
$$
Continuity handles both endpoints. In particular the linear factor in (2) is attained in the limit by the majority table.

## 3. Accounting for the trace normalization

For the two pre-transpose outputs $B,B'$ on a fixed leg, applying (2) to every unit test gives $d(B,B')\le t(\kappa_v)h(r)$, where $h(r)=r(1-r^2/3)$. Taking the trace instead contracts $\operatorname{Tr}_i G_v$ on exactly the same input legs, giving
$$
 d(\operatorname{Tr}B,\operatorname{Tr}B')\le t(\ell_{v,i})h(r).
$$
The condition number of the partial trace is at most $\kappa_v$ by tracing the spectral bounds. For positive scalar pairs $b,b'$ and $z,z'$ write $u=(b-b')/(b+b')$ and $w=(z-z')/(z+z')$. Dividing the first pair by the second gives signed relative difference $(u-w)/(1-uw)$. Its modulus is at most $(|u|+|w|)/(1+|u||w|)\le|u|+|w|$, by monotonicity in each signed argument. Apply this to directional quadratic forms and traces. Therefore
$$
 d(F(A),F(A'))\le Lh(r).                                             \tag{3}
$$
If the two traces agree on every output, the bound holds with $\max_v t(\kappa_v)$ replacing $L$ for this step.

Every output is definite, and $F$ is continuous on the compact convex product of trace-one PSD cones, so a fixed point exists by Brouwer. With $L\le1$, (3) precludes distinct fixed points since $h(r)<r$ for positive $r$. Comparing to the fixed point also gives geometric decay for $L<1$. At $L=1$ a positive distance satisfies $r_{s+1}^{-2}\ge r_s^{-2}+2/3$ whenever the next distance is positive, by $(1-x)^{-2}\ge1+2x$. Once zero, the difference stays zero. These comparisons imply ordinary norm convergence since $\|A-A'\|_{\rm op}\le 2d(A,A')$ for density matrices. The equal-trace observation follows by comparing the fixed points directly.

## 4. Consequences of compatible symmetries

Act on every message by conjugation at its receiving incidence. By covariance of the partial contraction, $B_{v,i}$ changes to $U_{v,i} B_{v,i} U_{v,i}^\dagger$. Its trace is unchanged. Transposing gives conjugation by the complex conjugate unitary, precisely the action at the receiving end. Hence the step commutes with the symmetry. Comparing any orbit to its transformed orbit always has equal traces. Equation (3) with the reduced constant proves decay of the symmetry defect, uniformly in the choice of symmetry. In particular every fixed point is invariant.

If all commutants consist of scalars, any fixed assignment must be maximally mixed, and it exists. For convergence of an arbitrary orbit, the closed group of compatible symmetries is compact, being a closed subgroup of a finite product of unitary groups. Averaging the conjugates of an iterate over the group gives the scalar state on each leg by invariance and trace one. Integrating the two Loewner bounds that define $d$ then gives the same bound on distance to this assignment.

If the commutants are abelian, choose an orthonormal basis diagonalizing each such algebra at one end of an edge and the conjugate basis at the other end. This preserves the Bell pairing and diagonalizes the opposite commutant too. Every fixed point is diagonal in these bases. Its diagonal entries necessarily solve scalar BP for the diagonal tables of the transformed $G_v$, since evaluating an output diagonal against diagonal inputs uses only those tables. Their ratios of largest to smallest entries are bounded by $\kappa_v$. For ratios strictly below five, the [diagonal uniqueness theorem of Zhang and Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/fb9c596438b2482c06d8aa18a34399dcbb4e3066/gram/jacobian.md), using their [four-variable bound](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/fb9c596438b2482c06d8aa18a34399dcbb4e3066/gram/covariance.md), gives at most one scalar assignment. Only the forward implication to the scalar equations is required. Existence finishes the proof. No global convergence assertion in this abelian case is needed.

In particular qubit matrices commuting at each vertex with the product of Pauli $Z$ on its incident legs have a compatible symmetry whose individual leg spectra are simple. A single such symmetry on all legs suffices, even if further symmetries exist.

## 5. Separation examples and sharpness

Use the simple graph $K_5$ and binary legs, and write $X,Y,Z$ for the usual Pauli matrices.

**An open family for Theorem A.** At every vertex set
$$
 G_0=I+a(X^{\otimes4}+Y^{\otimes4}+Z^{\otimes4}),\qquad G=G_0+E,\qquad
 1/3<a\le1/2,\qquad \|E\|_{\rm op}\le\epsilon
$$
with arbitrary Hermitian perturbations allowed independently at different vertices. The $X$ and $Z$ strings commute and their product is the $Y$ string. Their four joint sign sectors each have rank four by tracing the joint projections. Thus the eigenvalue extremes of $G_0$ are $1-a,1+3a$ and each one-leg trace is $2I$. Consequently
$$
 \kappa(G)\le\frac{1+3a+\epsilon}{1-a-\epsilon},\qquad
 \ell\le\frac{1+\epsilon}{1-\epsilon}.
$$
For
$$
 4a+3(2+a)\epsilon\le2,                                             \tag{4}
$$
both denominators are positive and substitution gives (1). At $a=49/100$ and $\epsilon=1/200$ the upper condition bound is $495/101$ and the lower bound by the same eigenvalue perturbation estimate is $493/103$. Thus the whole family is above the earlier general sufficient threshold of approximately $4.09668$ in [#2079](https://github.com/OpenRSI-Foundation/physics-commons/issues/2079).

Transposing one qubit flips exactly the $Y$ string, yielding an eigenvalue $1-3a$ in the joint minus-minus sector. At the indicated rational parameters this stays negative for the entire perturbation ball since the partial transpose of $E$ has operator norm at most its Frobenius norm, at most $4\epsilon$. The earlier bounded reweightings of products of local positive measurement effects have positive partial transpose. Thus that hypothesis fails throughout this ball. At $a=1/2$ and zero perturbation the condition number is five. Taking $a$ up to this endpoint from below gives open examples arbitrarily close to five.

**A family for Theorem B outside (1).** Put
$$
 G=I+4|\psi\rangle\langle\psi|,\qquad
 \psi=(|0000\rangle+|1111\rangle)/\sqrt2 .
$$
The Gram condition number is five and the partial-trace condition number is two, so the left side of (1) is $3/2$. Both simultaneous $X$ and simultaneous $Z$ are compatible unitary symmetries. Their one-leg commutant consists only of scalars. Hence every orbit converges to the maximally mixed assignment. This holds also replacing 4 by any positive number below 4. The example at 4 has a negative eigenvalue $-1$ after transposition of one leg. For coefficient $39/10$ it still has negative partial transpose and still fails (1).

**Sharpness for invariance.** Use [Zhang and Cui's example](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/fb9c596438b2482c06d8aa18a34399dcbb4e3066/gram/bifurcation.md) on $K_5$ with diagonal weight $1+c$ on the two constant strings and one otherwise. The simultaneous flip by $X$ is a symmetry. Homogeneous diagonal messages with probability $p$ of one obey $(1-2p)(1-cp(1-p))=0$. For every $c>4$ the two biased solutions are exchanged by this symmetry. Thus the threshold in the invariance statement cannot be raised. This example does not establish sharpness of the additional trace criterion (1).
