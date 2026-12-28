# High-distance codes whose gates on any number of copies are rigid

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Theorem

For every sufficiently large $n$ and each $1\le k\le n/8$, there exists a binary stabilizer subspace code $[[n,k,d]]$ with $d>n/8$ having the following property. Set
$$
 s=\left\lfloor n^{1/6}/\sqrt{\log n}\right\rfloor .
$$
For **every** finite number $M\ge1$ of identical blocks and **every** unitary $U$ preserving their joint code, suppose each one-wire matrix algebra spreads to at most $s$ physical wires under conjugation by $U$ and also by $U^\dagger$. Then, up to scalar and physical Pauli, $U$ applies the **same** binary linear transformation
$$
                 x\longmapsto A x,\qquad
                 A\in{\rm GL}(M,2),\qquad A^{\mathsf T}A=I
$$
to the $M$ computational bits at each coordinate. In particular it is a physical Clifford. For $M=1$ it is a physical Pauli up to phase. The assertion holds on the whole Hilbert space. Allowed unitary matrices and the number of blocks need not be fixed before choosing the code.

Orthogonality here refers to the binary dot product. Pauli corrections may be needed for stabilizer signs. Conversely, every such orthogonal matrix gives a code-preserving operation after a suitable Pauli correction. Its two spreading bounds are the largest column and row weights of $A$. The conclusion therefore gives a classification under the two specified bounds.

**Consequences for [PC-6852](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6852).** These codes may have positive rate or encode just one qubit. In every logical Pauli class a fractional packing with unit capacity per site has total mass at most $n/d<8$, since every representative uses at least $d$ sites. There is a positive threshold under local stochastic noise with ideal minimum-weight Pauli decoding. Any error supported on fewer than $n/16$ sites is correctable. Per block the failure probability is at most $2^n p^{\lceil n/16\rceil}$ by a union bound, so $p<2^{-16}$ suffices. The estimate is for a block, with no uniform joint failure claim for arbitrarily many blocks.

In the physical input model of [#12112](https://github.com/OpenRSI-Foundation/physics-commons/issues/12112), uniform local-noise preservation implies both spreading bounds eventually, as recalled in [the expansion proof](expansion.md). Hence even with arbitrary interblock gates and ordinary recovery acting identically on the code, these families cannot have dense generation. At arity $a\ge2$ a depth-$t$ circuit has both cones bounded by $a^t$, so a code-preserving circuit outside the classification requires $t>\log_a s$. This concerns the same encoding with exact unitary gates, including the case of any number of freely occupied copies. It imposes no restriction on other codes, measurement protocols or operations required to work only on specially prepared logical ancillas.

## The required Pauli rows

Use phases only when acting on states. Write $L$ for the binary span of independent commuting rows $P_1,\ldots,P_m$. In this section $P_r$ always denotes a **physical stabilizer**, with its sign when relevant. Write
$$
 \epsilon=1/(128s),\qquad m=\left\lfloor n/(s^2\sqrt{\log n})\right\rfloor .
$$
The [probability proof](planting.md) supplies the following four properties simultaneously for all sufficiently large $n$.

1. Each row has weight at most $2n\epsilon$. Each nonzero element of $L$ has weight at least $n\epsilon/4$. The only elements of $L$ supported on $\operatorname{supp}P_r$ are $0,P_r$.
2. Every two coordinates occur together in the support of some row.
3. Given a one-site Pauli $\sigma_i$ and a Pauli $Q$ of weight at most $s$ on one block, with $Q\notin\{0,\sigma_i\}$ modulo phase, at least $m\epsilon/8$ rows commute with $\sigma_i$ and anticommute with $Q$.
4. Let $\Gamma$ be **any** relation from the $n$ coordinates of one block to coordinates in any finite collection of blocks. Both degrees are at most $s$. Write $\Gamma_b(D)$ for the sites in block $b$ reached from a set $D$. Call row $r$ bad if for some $b$ there is an element of $L$ other than $0,P_r$ supported on $\Gamma_b(\operatorname{supp}P_r)$. Fewer than $m\epsilon/16$ rows are bad.

In 3 and below, a one-site Pauli acts nontrivially at its one indicated site. The universal quantifier over relations in 4 is crucial. Different gates or output blocks can give different bad rows.

## Completing the stabilizer

Choose a uniformly random isotropic space $S$ of dimension $n-k$ containing $L$. Equivalently choose a random isotropic space of dimension $n-k-m$ in the nondegenerate symplectic quotient $L^\perp/L$. For a fixed vector $v\notin L$, its probability of being in $S^\perp$ is zero outside $L^\perp$, and otherwise
$$
 \frac{2^{2(n-m)-(n-k-m)}-1}{2^{2(n-m)}-1}
 \ \le\ 2^{1-(n-k-m)}.
$$
This follows by transitivity on the nonzero quotient vectors, since any such vector extends to a symplectic basis. The number of Pauli labels of weight at most $n/8$ is at most $(n+1)2^{n(H_2(1/8)+(\log_2 3)/8)}$, where $H_2$ is binary entropy in bits. The exponent coefficient is strictly below $7/8$, and $m=o(n)$. A union bound therefore gives a completion with
$$
              \{v\in S^\perp: |v|\le n/8\}\subset L.             \tag{1}
$$
Choose commuting Hermitian generators with consistent signs. This proves the distance claim. Every nonidentity normalizer has weight at least $n\epsilon/4>2s$ for large $n$, also on a product of copies.

## How a row constrains a unitary

Fix $U$ and an output block $a$. Map each of its $n$ output coordinates to the input coordinates supporting the image of its matrix algebra under $U^\dagger$. The minimal supports give a relation $\Gamma$ as in 4. Indeed the output algebra at $j$ has backward support containing $i$ exactly when it fails to commute, after pullback, with some input operator at $i$. Conjugating this commutator shows equivalence to $j$ occurring in the forward support of $i$.

For any good row $P_r$ in this relation, put $D=\operatorname{supp}P_r$ and $E=\Gamma(D)$. The operator
$$
                     V=U^\dagger P_r^{(a)}U
$$
fixes all code vectors and is supported on $E$. Here and below a superscript indicates the copy. Since $|E|\le 2n\epsilon s<n/8$, every product-code stabilizer supported in $E$ restricts on each block to an element of $L$ by (1). Goodness says this element is $0$ or $P_r$.

Let $\Pi$ denote the joint code projector. The support of $\operatorname{Tr}_{E^c}\Pi$ is the common fixed space on $E$ of the stabilizers supported there. Indeed the stabilizer sum for $\Pi$ loses exactly the terms acting nontrivially outside $E$. From $V\Pi=\Pi$, the operator on $E$ defining $V$ fixes that whole support pointwise. Thus for **every** input block $b$ and every $\sigma_i$ commuting with $P_r$, the state $\sigma_i^{(b)}|\psi\rangle$ is also fixed by $V$ for every code state $|\psi\rangle$. Its restriction to $E$ remains supported on the same fixed space because the Pauli commutes with all those stabilizers.

Now expand $F=U\sigma_i^{(b)}U^\dagger$ in Paulis on its support of size at most $s$. Different terms have distinct syndromes because their product has weight at most $s$ and (1) and property 1 exclude a nonzero normalizer there. Their images of a nonzero code vector lie in mutually orthogonal syndrome spaces. The preceding paragraph implies $P_r^{(a)}F|\psi\rangle=F|\psi\rangle$ for every code state. It follows that **each** nonzero term commutes with $P_r^{(a)}$. There can be no cancellation of terms with negative sign under this stabilizer.

For such a term take its restriction $Q$ on block $a$. If $Q\notin\{0,\sigma_i\}$, property 3 supplies more detecting rows than can be bad in 4. A good detecting row contradicts the preceding conclusion. As $a$ was arbitrary, every term is a product of $\sigma_i$ on a subset of the copies, always at the **same coordinate** $i$. This applies separately to X, Y and Z.

## Classifying the remaining operations

Conjugation preserves the entire matrix algebra of each bundle of $M$ qubits at coordinate $i$, by containment and equality of dimensions. It therefore factors into unitaries $U_i$ on the bundles up to scalar. Indeed every automorphism here is inner, as is seen by mapping matrix units to matrix units in an orthonormal basis. After removing those unitaries the remaining operator commutes with all matrix units.

On one bundle, $U_i$ normalizes the full algebra diagonal in the computational basis, and also the one diagonal in the Hadamard basis, by the Z and X conclusions. Thus $U_i|x\rangle=\lambda_x|f(x)\rangle$ for a permutation $f$ of the binary vectors. It also permutes the vectors $2^{-M/2}\sum_x(-1)^{u\cdot x}|x\rangle$ up to phase, say by $g$ with phases $\mu_u$. Comparing coefficients gives
$$
              \lambda_x(-1)^{u\cdot x}=\mu_u(-1)^{g(u)\cdot f(x)} .
$$
Divide by the equation for $u=0$ and compare with $x=0$. Since $g(u)+g(0)$ runs through all vectors, every linear functional of $f(x)+f(0)$ is linear in $x$. Thus $f(x)=A_i x+f(0)$ and $\lambda_x$ is a character times a scalar. Up to Pauli and scalar the bundle unitary is binary linear. Its X and Z images for copy $b$ have binary vectors $A_i e_b$ and $A_i^{-\mathsf T}e_b$. The Y conclusion forces these to agree for each $b$, proving orthogonality.

Finally conjugate $P_r^{(b)}$ by $U$. This is a Pauli stabilizer because $U$ is now known to be Clifford and preserves the code. In each output block its support is inside $\operatorname{supp}P_r$, and all nonidentity labels agree with that row. By (1) and property 1 the restriction is zero or the entire row. Therefore each entry of $A_i$ is independent of $i$ on the support of each row. Property 2 gives one common $A$.

Conversely the common orthogonal transformation sends the binary product stabilizer space onto itself. Any sign discrepancy is a character of that space. Nondegeneracy of the ambient symplectic pairing realizes every such character by conjugation by a Pauli. Correcting signs in this way leaves the cones unchanged. The forward and reverse cone sizes follow from the columns of $A$ and $A^{-1}=A^{\mathsf T}$. This proves the classification.

## Context

[Lu and Liu, Appendix E](https://arxiv.org/pdf/2612.02000v2) study physical rigidity of a random CSS construction with a prescribed short logical string and a large gap. The argument here plants commuting **checks** instead, to handle linear distance, bounded disjointness and a block count uniform over all finite values. [Gross, Nezami and Walter](https://arxiv.org/abs/1712.08628) study additional tensor-power symmetries of stabilizer states and the Clifford commutant. Here code preservation allows a Pauli correction for signs and the dot product is taken modulo two. The proof above derives the necessity of that form for the codes constructed here.
