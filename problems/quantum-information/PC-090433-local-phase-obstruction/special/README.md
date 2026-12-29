# A four-point obstruction to a full logical T in the Pontryagin construction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The full-space requirement in [PC-90433](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548) matters even if the restriction on physical angles is dropped. This note examines [Li, Li, Han, Zheng and Liu, arXiv:2612.39619](https://arxiv.org/abs/2612.39619), using their definitions and their asserted cohomological properties. At logical level three they address selected binary inputs with all complementary logical bits fixed to zero, as specified in [§5.3, equation (5.59) and the text following it](https://arxiv.org/pdf/2612.39619#page=51).

On the **whole** logical space of that code, no nonconstant phase obtained from the indicated iterated Pontryagin square by an additive functional can act as a T on just one logical qubit and identity on all the others. The claim holds for any choice of encoding of the whole space, and includes arbitrary sums of these exponents. We also allow shifts of the cohomology input, changes of coordinates preserving affine four-point lines, diagonal Clifford corrections in the binary cohomology basis, arbitrary diagonal signs in that basis, and global phases. This is an obstruction to one proposed gate mechanism. It leaves open other gates on the same physical code and the existence of other codes.

A [separate theorem on physical T powers](physical.md) rules out a single full-space logical T by **any** integer physical T pattern on these cubical codes, including their local parity extensions. The proofs use different hypotheses. The four-point argument here also applies to the indicated Pontryagin phases at higher physical precision. The physical-pattern argument allows arbitrary local integer T choices independently of a cohomological formula.

## A spectral test

Let $V$ be a nonzero vector space over a field containing $\mathbf F_4$, and label a basis of a Hilbert space by $x\in V$, with $V$ finite. For a function $f:V\to\mathbf Z/8$ consider the gate with phases $\exp(2\pi i f(x)/8)$. Suppose
$$
              \sum_{\xi\in\mathbf F_4} f(t+\xi v)=0\pmod4
                   \qquad(t\in V,\ v\ne0).                       \tag{1}
$$
If this gate were a single logical T in any encoding, up to a global phase, its exponents would take precisely two adjacent values $a,a+1$ modulo eight. This follows from the spectrum, without any identification of a logical computational basis with the given basis. The sum on a line is then congruent modulo four to the number of occurrences of $a+1$ on that line. By (1) this number is zero or four. Every pair of points lies on such a line, so the exponent would be constant, a contradiction.

The test persists under addition of exponents, translations, any relabeling that maps these lines to lines, and addition of an arbitrary function with values in $4\mathbf Z/8$. An external global phase can be discarded before testing. In particular the result applies to products of the indicated diagonal gates and their conjugates by logical Pauli translations.

A diagonal Clifford in any binary linear coordinate system of $V$ also passes (1). After normalization its phase ratio on inputs differing in one bit is a fixed fourth root of unity times a sign, by conjugating the corresponding Pauli X. Modulo four its exponent therefore has constant even difference in each binary coordinate direction. It is the sum of a constant and twice a binary linear form modulo four. A four-point line is an affine plane over the binary field, where every such linear form takes the value one an even number of times.

## How many complementary bits must be fixed?

Let $S\subset V$ label a subset of the cohomological basis, and suppose all qubits in its span can be individually T-addressed by such gates, in one common encoding. The set $S$ cannot contain a full affine four-point line. On that line every addressing gate would have constant eigenvalue by the same count as above. This would give a joint eigenspace of dimension at least four. The joint eigenspaces of all the individual T gates on the encoded register have dimension one.

In particular, if $S=t+W$ is an affine binary subspace, then for a primitive cube root $\zeta\in\mathbf F_4$ one needs
$$
                        W\cap\zeta W=0,\qquad
                        2\dim_{\mathbf F_2}W\le \dim_{\mathbf F_2}V .
$$
Indeed, a nonzero $\zeta v$ in the intersection gives $v,\zeta v\in W$, hence the line $t+\mathbf F_4 v\subset S$. The dimension bound follows by taking the sum of the two binary subspaces. Thus fixing complementary coordinates in any binary linear basis must freeze at least half the input bits for full addressability of the remaining register by this mechanism. This dimension bound is sharp for the line-avoidance condition alone, as one sees by taking the binary span of an $\mathbf F_4$ basis of $V$. That example asserts no physical realization of the gates.

## The cohomology operation

Use the notation of the cited paper with $\ell=3$. The field $E$ contains $\mathbf F_4$ by [Definition 4.2](https://arxiv.org/pdf/2612.39619#page=19), since it contains the specified quadratic extensions in characteristic two. The input space is
$$
                     V=H^2(X_{\mathfrak p},\mathcal L_{X_{\mathfrak p}}(1)).
$$
The CSS logical basis is indexed by this space over $E$ regarded as a binary space, one vector per cocycle coset modulo coboundaries. The parity ancillas of [§5.3](https://arxiv.org/pdf/2612.39619#page=51) attach prescribed parity bits to computational strings and do not change that logical indexing.

For readability suppress $X_{\mathfrak p}$ and write
$$
    U(x)=P(x)\in H^4(W_2\mathcal L(2)),\qquad
    D(x)=P(U(x))\in H^8(W_3\mathcal L(4)).
$$
Here $W_j$ denotes the ring or sheaf of length-$j$ Witt vectors, and $P$ is the Pontryagin square in [equations (4.35)–(4.36), Proposition 4.6](https://arxiv.org/pdf/2612.39619#page=25). We use the operation as defined in that proposition. The exponent under consideration is
$$
                          f(x)=\Lambda(D(x))
$$
for any additive $\Lambda:H^8(W_3\mathcal L(4))\to\mathbf Z/8$. In particular this includes multiplication by an admissible multiplier, integration and application of the binary phase functional by [Theorem 4.7](https://arxiv.org/pdf/2612.39619#page=28) and (5.59). The [cochain realization (4.44)](https://arxiv.org/pdf/2612.39619#page=26) agrees with this operation on cocycles.

We need the following elementary properties. The ring structures of [Definition 4.4](https://arxiv.org/pdf/2612.39619#page=22) give scalar action by $E$ in characteristic two and by $W_j(E)$ after lifting. Scalar action is through degree zero. The lifted products descend to graded-commutative cup products on cohomology by [the cup-1 identity (2.16) and §2.3](https://arxiv.org/pdf/2612.39619#page=10). Truncation from $W_{j+1}$ to $W_j$ is onto on cochains by the coordinate formula [(2.19)](https://arxiv.org/pdf/2612.39619#page=11). Its kernel is killed by two and has square zero, as in [(4.38)](https://arxiv.org/pdf/2612.39619#page=25). Thus the kernel of the induced map on cohomology is also killed by two, and products of two classes in this kernel vanish. Indeed, if a cocycle truncates to a coboundary, lift a primitive as a cochain and subtract its coboundary. The new representative takes values in the truncation kernel. This uses no surjectivity on cohomology.

The defining cochain formula is the cup square plus a cup-1 term containing the coboundary of the lift. Truncation kills the latter term since the original input was a cocycle. Hence in cohomology
$$
               U(x)\bmod W_1=x^2,\qquad D(x)\bmod W_2=U(x)^2,         \tag{2}
$$
where the notation denotes truncation to the specified Witt length.

## Summing along an affine line

For $\xi\in\mathbf F_4$ write $[\xi]\in W_2(E)$ for the multiplicative Teichmüller lift. By (2) and squaring in characteristic two,
$$
                 U(t+\xi v)-U(t)-[\xi]^2 U(v)
$$
belongs to the kernel of truncation to $W_1$. This difference has zero square and is killed by two. Since the degrees are even, we obtain
$$
                 U(t+\xi v)^2=(U(t)+[\xi]^2 U(v))^2 .
$$
The four terms on the right sum to zero over $\xi$. Indeed $4=0$ in $W_2(E)$, and
$$
                     \sum_\xi [\xi]^2=\sum_\xi[\xi]^4=0 .
$$
For either exponent the nonzero terms are $1,\omega,\omega^2$ in some order, where $\omega$ is a lift of a primitive cube root. Their sum vanishes because $\omega^3=1$ and $\omega-1$ is a unit, its reduction being nonzero.

It follows that $\sum_\xi D(t+\xi v)$ truncates to zero in $H^8(W_2\mathcal L(4))$. It is therefore killed by two in $H^8(W_3\mathcal L(4))$. Any additive functional to $\mathbf Z/8$ maps such an element into $\{0,4\}$. This proves (1), and with it the asserted full-space obstruction.

## Direct check on the selected input subspace

Even without the affine-line argument there is a quick check on the specific multipliers in [Theorem 5.5, equation (5.32)](https://arxiv.org/pdf/2612.39619#page=43). There, for a source coefficient $x\in E$, the selected coordinate evaluates to a Frobenius power of its Teichmüller lift. On $x=1,\zeta,\zeta^2$ with $\zeta\in\mathbf F_4$ of order three these values sum to zero already in $W_3(E)$, while the value at zero is zero. The sum remains zero after taking the output functional. A T on the two selected binary values $0,1$ therefore cannot extend with only the same two phase values on that full field line.

This agrees with the stated subspace action in Li et al. A fixed binary input line of size two does not contain a four-point field line. The proof concerns the logical action, independently of the larger physical rotation level in their parity implementation. It gives no general impossibility result for [PC-90433](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548).

The [verification script](check_lines.py) checks the finite scalar and spectral identities and the binary subspace criterion in a small plane. See the [output](lines.txt) and [verification notes](trace/README.md) for its scope.

OpenAI Codex assisted with research, proof development and verification.
