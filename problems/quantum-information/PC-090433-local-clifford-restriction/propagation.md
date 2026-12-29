# Gates with bounded propagation on the two-dimensional complex

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We give two shorter extensions of the [two-dimensional theorem](README.md) with smaller sufficient radii. For larger radii, see the [monomial proof without a CSS assumption](monomial.md) and the [common-basis theorem](frame.md). Propagation at most $t$ means that conjugation in either direction takes an operator on any region to its closed $t$-neighborhood in the vertex metric. No circuit decomposition is assumed.

## Statement

Let $V$ carry a stabilizer code $\mathcal Q$ onto a stabilizer code $\mathcal Q'$ on the same qubits. Suppose the input checks have radius $r$ and $V$ has propagation at most $t$. Use [the geometry of the transfer lemma](transfer.md) with
$$
                  R_0>r+3t.
$$
Assume each ball of radius $243R_0+t$ contains fewer than $d$ physical qubits, and the **union** of the radius-$(485R_0+t)$ balls about the exceptional vertices also contains fewer than $d$. Here $d$ is the input distance. For either of the following hypotheses, $V$ acts as a Clifford isomorphism of the two codes, in stabilizer coordinates.

* **Pauli conjugation.** For every input Pauli $P$ preserving $\mathcal Q$, $V P V^\dagger$ is physically Clifford. This includes the whole physical third level of the Clifford hierarchy, defined by imposing the condition for every Pauli.
* **Basis permutation with phases.** The unitary $V$ is monomial in the computational basis and at least one of the codes is CSS. Both the permutation and the phases may be nonlinear functions of bits. Neither needs a degree bound.

In the second statement we will explicitly use the same input and output geometry in either direction. For an automorphism the trace argument in the [gate theorem](README.md) excludes T on one bit with identity on all others in **every** encoding of the whole code. This inference for arbitrary encodings concerns an automorphism, since otherwise the input and output coordinates may be chosen independently.

## 1. Shared facts

For a stabilizer label space $H\subseteq\mathbf F_2^{2n}$ and its symplectic orthogonal $N=H^{\perp_s}$, let a Pauli $P(x)$ represent each label $x$. Phases of representatives do not matter. Use the form
$$
               [(a,b),(c,e)]=a\cdot e+b\cdot c .
$$
The quotient $N/H$ labels logical Paulis. On a correctable region $J$, meaning here that the compression of every operator on $J$ is scalar, we have $N|_J=H|_J$. Indeed the symplectic annihilator of $H|_J$ there consists of normalizers supported in $J$, which must be stabilizers up to phase. This is also the annihilator of $N|_J$. By the Pauli basis, all regions of size less than $d$ are correctable. If the $t$-neighborhood of a region is correctable for the input then that region is correctable for the output, by pulling its operators back. In particular, the balls and exceptional union required at the unpadded radii in [the transfer lemma](transfer.md) are correctable on both sides.

The output admits stabilizer generators of radius $r+t$. For each input generator $g_i$ let $J_i$ be the $(r+t)$-ball about its center. The operator $Vg_iV^\dagger$ is supported in $J_i$. The reduced normalized projector of $\mathcal Q'$ on $J_i$ is proportional to the projector onto the common positive space of all signed output stabilizers supported there. This follows by tracing its Pauli expansion. The reduced support is contained in the positive space of $Vg_iV^\dagger$. Any vector fixed by all these local output stabilizers for every $i$ is therefore fixed by every $Vg_iV^\dagger$. This proves that their common space is exactly $\mathcal Q'$, hence they generate the output stabilizer. The last implication follows from the dimension formula for a Pauli stabilizer. For a CSS code one can split such a generating set into pure X and Z checks without increasing the supports, choosing the individual stabilizer signs. We may use the common check radius $r+t$ and the unpadded correctability conditions in either direction.

The transfer lemma allows different pairs of spaces in its three slots by taking their direct sum on disjoint coordinate copies at the same vertices, then ignoring the unused inputs in each slot. Restriction equality for the sum follows slot by slot. The physical distance assumption is tested on the original codes, since it is used only to prove those separate restriction equalities. A quantity which depends only on quotient labels can be evaluated after cleaning each input independently on the exceptional union $D$.

## 2. The physical Clifford conjugation condition

Write $H',N'$ for the output spaces. For $x\in N$ put
$$
        K_x=V P(x) V^\dagger
$$
and denote its binary symplectic matrix by $M_x$. For $y,z\in N'$ define
$$
        f(x,y,z)=[(M_x-I)y,z]\ \in\mathbf F_2 .
$$
The sign $(-1)^f$ is the group commutator of $K_x P(y) K_x^\dagger P(y)^\dagger$ with $P(z)$. On the output code all factors preserve the code. Consequently this sign depends only on the three logical labels. In particular it equals one if $x\in H$.

The pairing is a sum over output sites $j$. The summand at $j$ reads $z_j$ and the change in the Pauli label of $P(y)$ at $j$ after conjugation by $K_x$. To find the latter, test commutation against the single-site X and Z there. Conjugating either test back by $K_x$ first uses $V^\dagger$, then $P(x)^\dagger$, then $V$. The intermediate Pauli conjugation depends only on $x$ within radius $t$ of $j$. The result is a Pauli up to phase supported within radius $2t$, so the commutation test needs only $y$ there. If $x$ vanishes in this neighborhood the test returns the original single-site Pauli. If $y$ vanishes there the tested label and its original value are both zero. Thus every summand vanishes when any one of the three local inputs is zero. Since $2t<R_0-(r+t)$, transfer applies with $(H,N),(H',N'),(H',N')$. Cleaning proves $f=0$ on every normalizer triple.

We conclude $(M_x-I)y\in (N')^{\perp_s}=H'$ for all $y\in N'$. Hence conjugation by the induced logical $K_x$ sends every logical Pauli to itself up to sign. Those signs form a binary character by multiplication. Nondegeneracy of the symplectic form on $N'/H'$ realizes that character by a Pauli, and the remaining operator commutes with a full matrix basis. Thus $K_x$ acts by a logical Pauli up to phase. As this holds for every $x\in N$, $V$ induces a Clifford isomorphism.

## 3. Monomial evolution

By taking the inverse if needed we can assume the output CSS. By Pauli translations put both computational supports through zero, make the output checks positive, and arrange that the permutation maps zero to zero. These changes are possible because the support offsets solve the signed Z equations, the output X signs form a binary character, and an X translation by an element of the output support preserves the positive CSS space. These Pauli changes have zero propagation.

Write
$$
     V|x\rangle=e^{2\pi \mathrm i F(x)}|\pi(x)\rangle,\qquad
                  F(x)\in\mathbf R/\mathbf Z .
$$
The bit $\pi(x)_j$ depends only on the radius-$t$ input ball about $j$ by $V^\dagger Z_j V$. Each single-bit difference $F(x+e_j)-F(x)$ is local on the radius-$2t$ ball about $j$. Indeed the corresponding phase is the matrix element of $V X_j V^\dagger$ from $\pi(x)$ to $\pi(x+e_j)$. These two strings agree outside its support because the matrix element is nonzero. Reading their restrictions to its radius-$t$ ball uses only the stated input bits. Flipping the bits from zero in a fixed order and summing the associated increments writes $F-F(0)$ as a sum of radius-$2t$ functions. In each increment, bits not reached in this order are simply set to zero.

Use the flip and support spaces $(A,C)$ and $(A',C')$ as in [the gate theorem](README.md). They obey local restriction equality on both codes, as projections of the corresponding normalizer and stabilizer spaces, or by the pure-Z argument there. The monomial unitary permutes the supports of the two code projectors and their nonzero-entry blocks. It follows that $\pi$ restricts to a bijection $C\to C'$ carrying cosets of $A$ onto cosets of $A'$. Put $S'=(C')^\perp$. Since the output is CSS, $(S',(A')^\perp)$ also obeys local restriction equality, with local generators for $S'$.

For $x,y\in C,\ z\in(A')^\perp$, consider
$$
 f(x,y,z)=z\cdot\bigl(\pi(x+y)+\pi(x)+\pi(y)+\pi(0)\bigr).
$$
It depends only on $x,y$ modulo $A$ and $z$ modulo $S'$. Its local summands vanish if any one local input is zero. It vanishes for $x,y\in A$ since all four images are in a single output coset. Apply transfer and cleaning with $(A,C),(A,C),(S',(A')^\perp)$ to obtain $f=0$. The quotient bijection $C/A\to C'/A'$ is therefore linear.

It remains to control the phases in Clifford coordinates. Here is a direct choice of such coordinates for the possibly non-CSS source. Choose a basis of $C$ beginning with a basis $(a_i)$ of $A$. An input stabilizer flipping $a_i$ relates the amplitude at $x+a_i$ to the one at $x$ by a factor with additive phase $c_i+b_i\cdot x/2$, with $4c_i=0$. Commutation gives $b_i\cdot a_j=b_j\cdot a_i$, and squaring gives $2c_i+b_i\cdot a_i/2=0$ modulo one. In the chosen binary coordinates $u$ of $x$, with basis vectors $v_j$, choose a quadratic phase $q$ with linear coefficient $c_i$ on each initial coordinate and cross coefficient $(b_i\cdot v_j)/2$ on each pair $i<j$ with $i$ initial. Use zero on the remaining coefficients. Then $\Delta_{a_i}q(x)=c_i+b_i\cdot x/2$. The phase extends to a diagonal physical Clifford by completing the basis. In particular $q$ has vanishing third differences. Applying this Clifford to the positive uniform states on the cosets $x+A$ gives precisely an orthonormal input code basis. This is a stabilizer encoding since linear coset coordinates, the initial uniform superposition and the extension of $q$ use Clifford operations.

As the target basis consists of positive uniform coset states, $L=F+q$ is constant on each input coset. The threefold difference of $L$ at zero is that of $F$. It is a sum of local three-slot functions and vanishes on $A^3$. Transfer and cleaning give zero for every triple in $C$. The difference calculation in [Section 2 of the gate theorem](README.md) makes $L$ a Clifford phase on the logical quotient, by restriction to a linear complement. Combining with the quotient bijection proves the second assertion.

## 4. Consequences and limits

A unitary of propagation $t$ which takes even one unit vector of $\mathcal Q$ to a vector of $\mathcal Q$ must preserve the entire code under the stated assumptions. Indeed the expectation of every pulled-back local input check is one on that vector. Its support is correctable, so it has expectation one on all code vectors. The joint positive space is exactly the code. Thus, for the two classes above, preserving an arbitrary nonzero subspace already forces a Clifford action on the parent code.

A logical Clifford can nevertheless have a non-stabilizer invariant subspace with a T action. For instance $(S\otimes I)\operatorname{SWAP}$ fixes $|00\rangle$ and has eigenvalues $\pm e^{\mathrm i\pi/4}$ on the span of $|01\rangle,|10\rangle$. This is why the [stronger subspace conclusion for diagonal gates](README.md) is stated separately.

For a stabilizer subcode, a parent logical Clifford preserving it acts by a Clifford in the subcode stabilizer coordinates. Indeed in parent stabilizer coordinates the subcode is cut out by additional logical Paulis. The induced Clifford must normalize the resulting stabilizer. The same trace test again excludes T on a single bit of that whole subcode in any encoding.

The two gate classes here do not exhaust all locality-preserving unitaries. The argument also allows a fixed number of code blocks assigned to the same complex if the separate geometric and correctability assumptions hold for their tensor product.

OpenAI Codex assisted with mathematical development and verification.
