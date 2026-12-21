# Minimal-support product gates at the seven-dimensional endpoint

Let $P$ be any rank-seven projector on eleven qubits satisfying distance-four error detection, as in [PC-90452](https://github.com/OpenRSI-Foundation/physics-commons/issues/3585). Call a tensor product of one-qubit unitaries a symmetry if it preserves the code space. Identify operators differing by a global phase. The support counts nonscalar factors. Pointwise means the action on the code is scalar.

**Theorem.** There are at most **42** nonidentity product symmetries of support at most four. Every one has support exactly four. There is a single choice of local bases in which **all** of them are mutually commuting Pauli words up to phases. For each such word the two logical eigenspaces have uniform complementary parity distributions on its support in the eigenbases of its factors. No nonidentity product of support at most five can be pointwise. The full group of product symmetries modulo phases is finite.

The theorem is conditional on existence and makes no assumption of purity, a stabilizer parent, or a preassigned Pauli frame. In particular the conclusion about Pauli words is derived, not imposed. We give a quantitative lower frame bound for all single-site errors as well.

## 1. A short shadow certificate

Use the Shor–Laflamme normalization
$$ A_i=\frac1{49}\sum_{\mathrm{wt}(E)=i}|\mathrm{Tr}(PE)|^2,\qquad
 B_i=\frac1{7}\sum_{\mathrm{wt}(E)=i}\mathrm{Tr}(PEPE).$$
Let $M_{ij}=[x^i](1+3x)^{11-j}(1-x)^j$. Then $B=7MA/2048$, and $S=M\operatorname{diag}((-1)^j)A/2048$ is nonnegative. Indeed expand $P$ in Paulis. Conjugation by each letter gives the character signs defining $M$. For $S$ replace one copy of $P$ by $Y^{\otimes 11}\bar P Y^{\otimes 11}$, which flips each nonidentity letter and remains positive. The corresponding trace sums divided by 49 are nonnegative. See [Rains, Quantum shadow enumerators](https://arxiv.org/abs/quant-ph/9611001).

Error detection implies $B_i=A_i$ for $0\le i\le3$, with $A_0=1$. Expanding
$$392S_0+112S_1+56S_2-\sum_{i=0}^3(76,36,12,4)_i(B_i-A_i)$$
gives exactly
$$6-34A_1-16A_2-24A_3-7A_4-7A_5\ge0.\tag{1}$$
Here the tuple is indexed starting at zero. The verifier checks all twelve columns including the six vanishing high-weight coefficients. This is an ordinary two-copy certificate.

## 2. Pointwise symmetries and the one-site error frame

Write $\rho=P/7$. For any subset $T$ of $w\le5$ sites,
$$\operatorname{Tr}(\rho_T^2)=2^{-w}\left(1+\sum_{E\ne I,\,\mathrm{supp}(E)\subset T}|\mathrm{Tr}(\rho E)|^2\right)\le 2^{-w}(1+6/7).$$
Thus $\rho_T$ has rank strictly greater than $2^{w-1}$. A nonscalar product unitary on $T$ has eigenspaces of dimension at most $2^{w-1}$ by diagonalizing locally and fixing all indices except one nonscalar factor. A pointwise symmetry would require the marginal to be supported in one eigenspace. This excludes such symmetries. Every symmetry of support below four is pointwise by error detection and hence trivial.

Let $E_a$ run over identity and the 33 one-site Paulis. Define $G_{ab}=\operatorname{Tr}(\rho E_a^\dagger E_b)$. The 34 diagonal entries are one. A weight-one Pauli occurs up to phase in four ordered off-diagonal products, a weight-two Pauli in two. Hence
$$\|G-I\|_F^2=4A_1+2A_2\le3/4.$$
For a traceless Hermitian matrix of size 34, the square of any eigenvalue is at most $33/34$ times the squared Frobenius norm by Cauchy–Schwarz on the remaining eigenvalues. Therefore $G\succeq(1-\sqrt{99/136})I\succ I/7$. For arbitrary code vectors $v_a$, error detection now gives
$$\left\|\sum_a E_a v_a\right\|^2\ge(1-\sqrt{99/136})\sum_a\|v_a\|^2.$$
The error span has dimension 238 even if the Gram matrix has off-diagonal terms. This does not assert purity.

For finiteness consider the closed code-preserving subgroup of $SU(2)^{11}$. An infinitesimal symmetry would give a traceless sum of single-site Hamiltonians preserving the code, hence acting there as a scalar. Subtracting that scalar contradicts the frame bound unless all the coefficients vanish. The compact group therefore has dimension zero and is finite. Passing to projective products preserves finiteness.

## 3. Four factors force a parity test

Let $U$ have support four. Diagonalize its four factors. Its logical restriction has at least two distinct eigenvalues. Fix one site $i$ of the four. The distribution of the other three bits is identical in every normalized logical state by error detection. Choose a triple of positive probability. For every logical eigenvalue the triple must have a completion to that eigenvalue. There are only two completions and their products of phases are distinct. Thus there are exactly two logical eigenvalues.

For any triple of positive probability the two logical eigensectors choose opposite values of bit $i$ with certainty conditional on the triple. Both sectors have the same one-bit distribution, so each bit is balanced. In particular, in the first sector there are triples for which the required bit is zero and triples for which it is one. Taking the ratio of the two logical eigenvalues for these two types of triple shows that the local eigenvalue ratio equals its inverse. It is therefore $-1$. This holds at all four sites.

Removing a global phase makes $U$ a product of four traceless Hermitian involutions. Its sectors have opposite parity. Their proper marginal distributions agree. The equal mixture of any one normalized state from each sector has every nonconstant diagonal Walsh coefficient zero. For the full parity character this follows by mixing, and for a nonempty proper subset the moment equals the complementary moment times the sector parity, hence vanishes by agreement between the two sectors. The mixture is uniform on all sixteen strings, so each sector is uniform on its eight strings.

## 4. A common local frame and the count

Consider any two such products. For different supports their commutator has support at most three, so it is scalar by §2. If the supports coincide, their product has support at most four. By §3 its projective square is identity, which for two involutions gives projective commutation again. A tensor product that is scalar has each factor scalar. Two qubit axes whose involutions commute projectively are parallel or orthogonal, by the Pauli multiplication rule. All directions occurring at each site thus lie on at most three mutually orthogonal lines. A single local rotation at each site takes these lines to coordinate axes.

In this frame any anticommuting pair would restrict to two invertible anticommuting matrices in dimension seven, impossible by taking determinants. Hence these Pauli representatives commute. Distinct projective products give distinct Pauli labels. Every restriction has eigenvalues in $\{1,-1\}$ and therefore has odd trace of absolute value at least one. Apply (1) in the common frame (distance is invariant under local unitaries). The number of labels is at most $49 A_4\le42$.

## Scope and verification

These conditions can reject proposed symmetry classes of codes. They leave the unrestricted interval 4 through 7 open. [#4700](https://github.com/OpenRSI-Foundation/physics-commons/issues/4700) reports stabilizer-parent and three-copy bounds. Our argument is independent of those claims and does not require any of the three-copy data. The two scripts check the exact identity and the discrete multiplicities and constants used above.
